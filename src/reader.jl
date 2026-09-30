"""
    read_data_list(path_to_data_or_list::String)

The main entry point for reading *.{data,list} files from Philips' MR systems.

This function only really _reads_ in the data but does not sort it into, for example,
k-spaces.

# Arguments
- `path_to_data_or_list::String`: The path to the data and list files (without extension).
- `remove_empty_fields::Bool=true`: If true, remove fields for which there are no samples.

# Returns
- `samples_per_type::NamedTuple`: A NamedTuple with each field being an array of samples
  corresponding to one of the types of "complex data vectors" (see
  `COMPLEX_DATA_VECTOR_TYPES`).
- `attributes_per_type::NamedTuple`: A NamedTuple with each field being a DataFrame
  containing attributes corresponding to one of the types of "complex data vectors" (see
  `COMPLEX_DATA_VECTOR_TYPES`).
- `info::Vector{String}`: General information about the scan.

# Notes
The .data and .list file should have the same name (except for the extension). The `path` is
not required to have an extension since this function will append .data and .list to the
path to read the respective files.

For Gyroscan SW release 12 and newer, `.list` files with dropped `STD` rows are repaired
automatically before parsing. When a repair is applied, the original file is kept as
`<filename>.list.corrupt`.
"""
function read_data_list(path_to_data_or_list::String; remove_empty_fields::Bool=true)

    # Remove extension from path if any
    path, _ = splitext(path_to_data_or_list)

    # Read in the .list file to get a DataFrame with attributes and general info
    attributes, info = _read_list_file("$path.list")

    # Split the attributes DataFrame into a separate DataFrame for each type
    attributes_per_type = _split_attributes_per_type(attributes)

    # Read the samples of each type from the .data file using the LIST offsets
    _warn_if_data_not_fully_indexed("$path.data", attributes.offset, attributes.size)
    samples_per_type = Dict{Symbol,Any}()
    for (type, attrs) in pairs(attributes_per_type)
        samples_per_type[type] = read_samples("$path.data", attrs)
    end
    samples_per_type = NamedTuple(samples_per_type)

    # Remove the fields for which there are no samples if requested
    if remove_empty_fields
        samples_per_type, attributes_per_type = _remove_empty_fields(samples_per_type, attributes_per_type)
    end

    return samples_per_type, attributes_per_type, info
end

"""
    read_list(path_to_list_file::String)

Read the LIST index and general scan information without reading the DATA file. Return
attributes grouped by vector type and the general information lines. For Gyroscan release
12 and newer, a LIST file with dropped `STD` rows is repaired before it is parsed.
"""
function read_list(path_to_list_file::String)
    attributes, info = _read_list_file(path_to_list_file)
    return _split_attributes_per_type(attributes), info
end

"""
    read_samples(path_to_data_file::String, attributes::DataFrame)

Read only the DATA vectors described by `attributes`, concatenated in LIST row order.
The attributes can be one type from a previously parsed LIST file, such as `STD` or `NOI`.
The DATA file is memory mapped while copying those vectors, so unrelated sample types are
neither read nor allocated.
"""
function read_samples(path_to_data_file::String, attributes::DataFrame)
    bytes_per_sample = sizeof(COMPLEX_ELTYPE)
    sample_count = sum(attributes.size) ÷ bytes_per_sample
    samples = Vector{COMPLEX_ELTYPE}(undef, sample_count)
    isempty(samples) && return samples

    data_bytes = filesize(path_to_data_file)
    data_bytes % bytes_per_sample == 0 || throw(DimensionMismatch(
        "DATA file size is not a multiple of a complex sample"))

    open(path_to_data_file, "r") do io
        raw = Mmap.mmap(io, Vector{COMPLEX_ELTYPE},
            (data_bytes ÷ bytes_per_sample,))
        # Pass the columns through a function barrier: DataFrame column access is not
        # type-stable, which otherwise allocates on every row.
        _copy_data_vectors!(samples, raw, attributes.offset, attributes.size)
    end

    return samples
end

function _copy_data_vectors!(samples, raw, offsets, sizes)
    bytes_per_sample = sizeof(COMPLEX_ELTYPE)
    destination = 1
    for i in eachindex(offsets, sizes)
        offsets[i] % bytes_per_sample == 0 || throw(DimensionMismatch(
            "LIST offset at row $i is not sample aligned"))
        sizes[i] % bytes_per_sample == 0 || throw(DimensionMismatch(
            "LIST size at row $i is not sample aligned"))
        source = offsets[i] ÷ bytes_per_sample + 1
        count = sizes[i] ÷ bytes_per_sample
        copyto!(samples, destination, raw, source, count)
        destination += count
    end
    return samples
end

"""
    repair_list_file(path_to_list_file::String)

Repair a Philips `.list` file affected by dropped `STD` rows in the data-vector index.

The repair logic uses the declared number of coil channels from the header and reconstructs
single missing `STD` rows whenever a channel sequence skips exactly one channel within an
otherwise unchanged acquisition group. Offsets are corrected globally so that the repaired
index matches the `.data` file layout.

Files from Gyroscan software releases older than 12, or release 12+ files that do not need
repair, are returned unchanged.

The original `.list` file is renamed to `<filename>.list.corrupt` and the repaired file is
written using the original `<filename>.list` path.

# Arguments
- `path_to_list_file::String`: Path to the corrupted `.list` file.

# Returns
- `String`: Path to the repaired `.list` file.
"""
function repair_list_file(path_to_list_file::String)

    _validate_path(path_to_list_file, ".list")

    lines = readlines(path_to_list_file)
    _repair_list_file_if_needed(path_to_list_file, lines)

    return path_to_list_file
end

"""
    _read_list_file(path_to_list_file::String)

First, read a .list file into a vector of strings, each representing a line in the .list
file.

The .list file contains (in Philips' words):

1. "general information"

    Examples of general are the maximum kx, ky and kz indices, oversampling factors and the
    number of channels.

    The general information is found in lines that start with "#" or ".".

2. "attributes" of the "complex data vectors" in the corresponding .data file.

    For example, each "complex data vector" could be a readout and the attributes tell which
    channel and ky index the readout corresponds to, how many bytes of data it contains and
    at what offset in the .data file it starts.

    The attributes are found in lines that do *not* start with "#" or ".".

# Returns
- `attributes::DataFrame`: A DataFrame containing the attributes of the "complex data
  vectors" in the .data file.
- `general_info::Vector{String}`: A vector of strings, each representing a line with general
  information contained in the .list file.

For Gyroscan SW release 12 and newer, corrupted `.list` files with dropped `STD` rows are
repaired automatically before the attributes are extracted.
"""
function _read_list_file(path_to_list_file::String)

    # Validate that the file extension is .list and that the file is not empty
    _validate_path(path_to_list_file, ".list")

    # Read the .list file and repair it in-place if Gyroscan 12+ corruption is detected
    list_lines = readlines(path_to_list_file)
    list_lines = _repair_list_file_if_needed(path_to_list_file, list_lines)

    # Extract the lines with general scan information at the start of the list file
    general_info = _extract_general_info(list_lines)

    # Extract attributes of the "complex data vectors" and store as DataFrame
    attributes = _extract_attributes(list_lines)

    return attributes, general_info
end
