"""
    _validate_path(path_to_file::String, expected_extension)

Check that the extension of `path_to_file` is as expected and that the file at that location
is not empty. Throw an error if either of these conditions is not met.
"""
function _validate_path(path_to_file::String, expected_extension::String)

    # Get the extension of the file
    extension = splitext(path_to_file) |> last

    # If expected_extension starts with a dot, remove it
    if startswith(expected_extension, ".")
        expected_extension = expected_extension[2:end]
    end

    # Check that extension is as expected
    if extension != ".$expected_extension"
        throw(DomainError("Invalid file extension: expected '.data',
        got '.$expected_extension'"))
    end

    # Check that the file is not empty
    if (filesize(path_to_file) == 0)
        throw(DomainError("File is empty: $path_to_file"))
    end

    return nothing
end

"""
    _extract_general_info(list_lines::Vector{String})

Extract the lines that contain "general information" (Philips' words).

These lines always start with either '#' or '.'
"""
function _extract_general_info(list_lines::Vector{String})

    # Extract lines that start with "#" or "."
    is_info_line = line -> startswith(line, "#") || startswith(line, ".")
    general_info = filter(is_info_line, list_lines)

    # Throw an error if no general information is found
    if isempty(general_info)
        error("No general information found in .list file")
    end

    return general_info
end

"""
_extract_attributes(list_lines::Vector{String})

Extract the attributes for each of the _complex data vectors_ from the .list file.

The attributes are found in the lines that do *not* start with "#" or ".". The attributes
are first read in as a `Vector` of `Strings`. Then, the attributes are converted into a
`DataFrame`.

CSV.read parses the attributes into their respective column types. Space-delimited rows are
passed directly to CSV; rows with other whitespace separators use the original normalization
path.
"""
function _extract_attributes(list_lines)

    # These are lines that do *not* start with "#" or "."
    is_attributes_line = line -> !(startswith(line, "#") || startswith(line, "."))
    attributes_lines = filter(is_attributes_line, list_lines)

    # Throw an error if no attributes are found
    if isempty(attributes_lines)
        error("No attributes found in .list file")
    end

    # The attributes are stored as a Vector{String}. Now we convert them into a DataFrame.

    # Extract the names of the attributes from the .list file to be used as header in the
    # DataFrame
    attribute_names = _get_attributes_header(list_lines)

    # Fast path: LIST rows are a type string followed by integers. Fall back to CSV for
    # anything that does not fit that layout.
    attributes_df = _parse_integer_attribute_lines(attributes_lines, attribute_names)
    isnothing(attributes_df) || return attributes_df

    attributes_str = join(attributes_lines, "\n")
    csv_options = (; header=attribute_names, normalizenames=true)

    # Most LIST files use spaces only. CSV can parse repeated spaces directly, avoiding
    # one string allocation and a regex replacement for every data-vector row.
    if !occursin(r"[\t\r\x0b\f]", attributes_str)
        return CSV.read(IOBuffer(attributes_str), DataFrame;
            csv_options..., delim=' ', ignorerepeated=true, stripwhitespace=true)
    end

    # Preserve support for rows containing other whitespace separators.
    attributes_lines = replace.(lstrip.(attributes_lines, ' '), r"\s+" => ",")
    return CSV.read(IOBuffer(join(attributes_lines, "\n")), DataFrame;
        csv_options...)
end

"""
    _parse_integer_attribute_lines(attributes_lines, attribute_names)

Parse the data vector rows of a .list file into a DataFrame. Each row is the vector type
(e.g. "STD") followed by integers, separated by whitespace. This is several times faster
than CSV.read for large .list files.

Returns `nothing` if any row does not look like that, so the caller can fall back to CSV.
"""
function _parse_integer_attribute_lines(attributes_lines, attribute_names)

    # Skip empty lines, like CSV.read does
    rows = filter(line -> !isempty(strip(line)), attributes_lines)

    types = Vector{String}(undef, length(rows))
    columns = [Vector{Int}(undef, length(rows)) for _ in 2:length(attribute_names)]

    for (row, line) in enumerate(rows)
        _parse_attribute_line!(types, columns, row, line) || return nothing
    end

    # Same column names as CSV.read with normalizenames=true (e.g. "n.a." becomes "n_a_")
    names = [replace(name, r"[^A-Za-z0-9_]" => "_") for name in attribute_names]

    return DataFrame(AbstractVector[types, columns...], names; copycols=false)
end

# Parse one row of the .list file into `types[row]` and `columns[j][row]`. Returns false if
# the row does not have the expected layout. This loops over the bytes of the line because
# split() and parse() are too slow for .list files with around a million rows.
function _parse_attribute_line!(types, columns, row, line)
    bytes = codeunits(line)

    # First field: the vector type
    i = _skip_whitespace(bytes, 1)
    start = i
    while i <= length(bytes) && !_is_whitespace(bytes[i])
        i += 1
    end
    i > start || return false
    types[row] = _type_string(SubString(line, start, i - 1))

    # Remaining fields: integers
    for column in columns
        i = _skip_whitespace(bytes, i)
        value, i = _parse_int(bytes, i)
        isnothing(value) && return false
        column[row] = value
    end

    # There should be nothing left on the line
    return _skip_whitespace(bytes, i) > length(bytes)
end

_is_whitespace(byte) = byte == UInt8(' ') || byte == UInt8('\t') || byte == UInt8('\r')

function _skip_whitespace(bytes, i)
    while i <= length(bytes) && _is_whitespace(bytes[i])
        i += 1
    end
    return i
end

# Parse the integer starting at bytes[i]. Returns the integer (or `nothing` if there is no
# valid integer) and the index just after it.
function _parse_int(bytes, i)
    negative = i <= length(bytes) && bytes[i] == UInt8('-')
    if negative
        i += 1
    end

    start = i
    value = 0
    while i <= length(bytes) && UInt8('0') <= bytes[i] <= UInt8('9')
        value = 10 * value + (bytes[i] - UInt8('0'))
        i += 1
    end

    # Invalid if there were no digits, or if the number is followed by something other
    # than whitespace (e.g. "1.5" or "12abc")
    if i == start || (i <= length(bytes) && !_is_whitespace(bytes[i]))
        return nothing, i
    end

    return (negative ? -value : value), i
end

# Reuse the strings in COMPLEX_DATA_VECTOR_TYPES instead of creating a new string per row
function _type_string(type)
    i = findfirst(==(type), COMPLEX_DATA_VECTOR_TYPES)
    return isnothing(i) ? String(type) : COMPLEX_DATA_VECTOR_TYPES[i]
end

"""
    _get_attributes_header(list_lines::Vector{String})

Extracts the names of the "attributes" from the .list file.

It searches for the line containing "START OF DATA VECTOR INDEX" and extracts the attribute
names from the line two lines below that. The attribute names are stored as a vector of
strings.

The attribute names are intended to be used to create column names of a DataFrame holding
the attributes.
"""
function _get_attributes_header(list_lines::Vector{String})

    # Look for the line containing "START OF DATA VECTOR INDEX"
    i = findfirst(contains("START OF DATA VECTOR INDEX"), list_lines)

    if isnothing(i)
        error("Could not find 'START OF DATA VECTOR INDEX' in .list file")
    end

    # Two lines below the "START OF DATA VECTOR INDEX" line is the line containing the names
    # of the attributes.
    ATTRIBUTES_HEADER_OFFSET = 2
    attributes_header = list_lines[i+ATTRIBUTES_HEADER_OFFSET]

    # Remove the "# " from the beginning of the line
    attributes_header = replace(attributes_header, r"#\s+" => "")
    # Remove remaining whitespace and replace with commas
    attributes_header = replace(attributes_header, r"\s+" => ",")
    # Split into a vector of strings
    attributes_header = split(attributes_header, ',')
    # Convert SubString{String} to String
    attributes_header = String.(attributes_header)

    return attributes_header
end

"""
    _split_attributes_per_type(attributes::DataFrame)

Split the attributes DataFrame into a NamedTuple of DataFrames for each type.

# Arguments
- `attributes::DataFrame`: The DataFrame containing the attributes data.

# Returns
- `NamedTuple`: A NamedTuple where each field corresponds to a type and contains a DataFrame
  with the attributes of that type.
"""
function _split_attributes_per_type(attributes)
    row_indices = _row_indices_per_type(attributes.typ)

    attributes_per_type = Dict{Symbol,DataFrame}()
    for type in COMPLEX_DATA_VECTOR_TYPES
        attributes_per_type[Symbol(type)] = attributes[row_indices[type], :]
    end
    return NamedTuple(attributes_per_type)
end

# Function barrier: `attributes.typ` is not type-stable when accessed from a DataFrame
function _row_indices_per_type(types)
    row_indices = Dict(type => Int[] for type in COMPLEX_DATA_VECTOR_TYPES)
    for (i, type) in enumerate(types)
        indices = get(row_indices, type, nothing)
        isnothing(indices) || push!(indices, i)
    end
    return row_indices
end

"""
    _num_bytes_to_num_samples(bytes::Int)

Converts the number of `bytes` to the number of samples based on the size of the raw data
type (`ComplexF32`).
"""
function _num_bytes_to_num_samples(bytes::Int)
    # Check that the number of bytes is divisible by the size of the raw data type
    if bytes % sizeof(COMPLEX_ELTYPE) != 0
        error("bytes is not divisible by sizeof(COMPLEX_ELTYPE), result may not be an integer")
    end
    return bytes ÷ sizeof(COMPLEX_ELTYPE)
end

"""
    _warn_if_data_not_fully_indexed(path_to_datafile::String, offsets, sizes)

Warn when the data vectors in the LIST file do not end exactly at the end of the .data file.
Otherwise we might have missed some samples.
"""
function _warn_if_data_not_fully_indexed(path_to_datafile::String, offsets, sizes)
    indexed_bytes = 0
    for (offset, size) in zip(offsets, sizes)
        indexed_bytes = max(indexed_bytes, offset + size)
    end
    if indexed_bytes != filesize(path_to_datafile)
        @warn "Did not reach end of file"
    end
    return nothing
end

"""
    _offset_and_size_to_range(offset::Int, size::Int)

The .list file contains `offset` and `size` of each complex data vector in the .data file
(in bytes). This function converts the `offset` and `size` to a range to extract the complex
data vector from the `samples` vector that is returned by the `read_data_list` function.
"""
function _offset_and_size_to_range(offset::Int, size::Int)
    start = _num_bytes_to_num_samples(offset) + 1 # correct for 0-based indexing
    stop = start + _num_bytes_to_num_samples(size) - 1
    return start:stop
end

"""
    _remove_empty_fields(samples_per_type::NamedTuple, attributes_per_type::NamedTuple)

Remove the fields of both `samples_per_type` and `attributes_per_type` for which there are
no samples/rows in the DataFrame.
"""
function _remove_empty_fields(samples_per_type::NamedTuple, attributes_per_type::NamedTuple)

    # Check that both NamedTuples have the same fields before filtering
    @assert propertynames(samples_per_type) == propertynames(attributes_per_type)

    # Create Dicts that will hold the non-empty fields only
    samples_dict = Dict{Symbol,Any}()
    attributes_dict = Dict{Symbol,Any}()

    for (key, value) in pairs(samples_per_type)
        if !isempty(value)
            samples_dict[key] = value
        end
    end

    for (key, value) in pairs(attributes_per_type)
        if !isempty(value)
            attributes_dict[key] = value
        end
    end

    # Convert dictionaries back to NamedTuples
    samples_per_type_filtered = NamedTuple(samples_dict)
    attributes_per_type_filtered = NamedTuple(attributes_dict)

    # Check that both NamedTuples have the same fields after filtering
    @assert propertynames(samples_per_type_filtered) ==
            propertynames(attributes_per_type_filtered)

    return samples_per_type_filtered, attributes_per_type_filtered
end

function _repair_list_lines(list_lines::Vector{String})

    nchan = _get_num_coil_channels(list_lines)
    start_idx, end_idx = _get_data_vector_index_bounds(list_lines)

    prefix_lines = list_lines[1:start_idx]
    index_lines = list_lines[start_idx+1:end_idx-1]
    suffix_lines = list_lines[end_idx:end]

    repaired_index_lines, did_repair = _repair_data_vector_index_lines(index_lines, nchan)

    if !did_repair
        return list_lines, false
    end

    return vcat(prefix_lines, repaired_index_lines, suffix_lines), true
end

function _write_list_lines(path::String, lines::Vector{String})
    open(path, "w") do io
        for (index, line) in enumerate(lines)
            if index > 1
                write(io, "\n")
            end
            write(io, line)
        end
    end
end

function _repair_list_file_if_needed(path_to_list_file::String, list_lines::Vector{String})
    _needs_list_repair(list_lines) || return list_lines

    repaired_lines, did_repair = _repair_list_lines(list_lines)
    did_repair || return list_lines

    backup_path = "$path_to_list_file.corrupt"
    if isfile(backup_path)
        error("Backup file already exists: $backup_path")
    end

    temp_path, temp_io = mktemp(dirname(path_to_list_file))
    close(temp_io)
    moved_original = false

    try
        _write_list_lines(temp_path, repaired_lines)
        mv(path_to_list_file, backup_path)
        moved_original = true
        mv(temp_path, path_to_list_file; force=true)
    catch
        isfile(temp_path) && rm(temp_path; force=true)
        if moved_original && !isfile(path_to_list_file) && isfile(backup_path)
            mv(backup_path, path_to_list_file; force=true)
        end
        rethrow()
    end

    return repaired_lines
end

function _needs_list_repair(list_lines::Vector{String})
    release_major = _try_get_gyroscan_release_major(list_lines)
    return !isnothing(release_major) && release_major >= 12
end

function _try_get_gyroscan_release_major(list_lines::Vector{String})
    for line in list_lines
        if occursin("Gyroscan SW release", line)
            match_result = match(r":\s*(\d+)", line)
            if isnothing(match_result)
                error("Could not parse Gyroscan SW release from .list file")
            end
            return parse(Int, match_result.captures[1])
        end
    end

    return nothing
end

function _get_gyroscan_release_major(list_lines::Vector{String})
    release_major = _try_get_gyroscan_release_major(list_lines)
    isnothing(release_major) && error("Could not find Gyroscan SW release in .list file")
    return release_major
end

function _get_num_coil_channels(list_lines::Vector{String})
    for line in list_lines
        if occursin("number of coil channels", line)
            match_result = match(r":\s*(\d+)\s*$", line)
            if isnothing(match_result)
                error("Could not parse number of coil channels from .list file")
            end
            return parse(Int, match_result.captures[1])
        end
    end
    error("Could not find number of coil channels in .list file")
end

function _get_data_vector_index_bounds(list_lines::Vector{String})
    start_idx = findfirst(contains("START OF DATA VECTOR INDEX"), list_lines)
    end_idx = findfirst(contains("END OF DATA VECTOR INDEX"), list_lines)

    if isnothing(start_idx) || isnothing(end_idx) || end_idx <= start_idx
        error("Could not determine data vector index bounds in .list file")
    end

    return start_idx, end_idx
end

function _repair_data_vector_index_lines(index_lines::Vector{String}, nchan::Int)

    entries = [_parse_list_index_line(line) for line in index_lines]
    repaired_entries = Any[]
    inserted_bytes = 0
    did_repair = false

    for i in eachindex(entries)
        entry = entries[i]
        entry isa String && push!(repaired_entries, entry)
        entry isa NamedTuple || continue

        corrected_entry = _shift_offset(entry, inserted_bytes)
        push!(repaired_entries, corrected_entry)

        next_index = _find_next_entry(entries, i + 1)
        if isnothing(next_index)
            continue
        end

        next_entry = entries[next_index]
        @assert next_entry isa NamedTuple

        if _should_insert_missing_std_row(corrected_entry, next_entry, nchan)
            missing_entry = _make_missing_std_row(corrected_entry, next_entry, nchan)
            push!(repaired_entries, missing_entry)
            inserted_bytes += missing_entry.size
            did_repair = true
        end
    end

    if !did_repair
        return index_lines, false
    end

    return [_format_list_index_entry(entry) for entry in repaired_entries], true
end

function _parse_list_index_line(line::String)
    stripped = strip(line)
    if isempty(stripped) || startswith(stripped, "#") || startswith(stripped, ".")
        return line
    end

    fields = split(stripped)
    if length(fields) != 21
        error("Unexpected number of columns ($(length(fields))) in data vector index line: $line")
    end

    numeric = parse.(Int, fields[2:end])

    return (
        typ=fields[1],
        mix=numeric[1],
        dyn=numeric[2],
        card=numeric[3],
        echo=numeric[4],
        loca=numeric[5],
        chan=numeric[6],
        extr1=numeric[7],
        extr2=numeric[8],
        ky=numeric[9],
        kz=numeric[10],
        na=numeric[11],
        aver=numeric[12],
        sign=numeric[13],
        rf=numeric[14],
        grad=numeric[15],
        enc=numeric[16],
        rtop=numeric[17],
        rr=numeric[18],
        size=numeric[19],
        offset=numeric[20],
    )
end

function _format_list_index_entry(entry::String)
    return entry
end

function _format_list_index_entry(entry::NamedTuple)
    return lpad(entry.typ, 5) *
           lpad(string(entry.mix), 6) *
           lpad(string(entry.dyn), 6) *
           lpad(string(entry.card), 6) *
           lpad(string(entry.echo), 6) *
           lpad(string(entry.loca), 6) *
           lpad(string(entry.chan), 6) *
           lpad(string(entry.extr1), 6) *
           lpad(string(entry.extr2), 6) *
           lpad(string(entry.ky), 6) *
           lpad(string(entry.kz), 6) *
           lpad(string(entry.na), 6) *
           lpad(string(entry.aver), 6) *
           lpad(string(entry.sign), 6) *
           lpad(string(entry.rf), 6) *
           lpad(string(entry.grad), 6) *
           lpad(string(entry.enc), 6) *
           lpad(string(entry.rtop), 6) *
           lpad(string(entry.rr), 6) *
           lpad(string(entry.size), 7) *
           " " * string(entry.offset)
end

function _find_next_entry(entries::Vector, start_index::Int)
    for i in start_index:length(entries)
        entries[i] isa NamedTuple && return i
    end
    return nothing
end

function _shift_offset(entry::NamedTuple, inserted_bytes::Int)
    return merge(entry, (offset=entry.offset + inserted_bytes,))
end

function _should_insert_missing_std_row(current::NamedTuple, next::NamedTuple, nchan::Int)
    current.typ == "STD" || return false
    next.typ == "STD" || return false
    expected_next = mod(current.chan + 1, nchan)
    missing_next = mod(current.chan + 2, nchan)

    if _same_std_group_except_channel(current, next)
        return next.chan == missing_next && next.chan != expected_next
    end

    return _is_missing_end_of_std_group(current, next, nchan) ||
           _is_missing_start_of_std_group(current, next, nchan)
end

function _same_std_group_except_channel(a::NamedTuple, b::NamedTuple)
    return a.mix == b.mix &&
           a.dyn == b.dyn &&
           a.card == b.card &&
           a.echo == b.echo &&
           a.loca == b.loca &&
           a.extr1 == b.extr1 &&
           a.extr2 == b.extr2 &&
           a.ky == b.ky &&
           a.kz == b.kz &&
           a.na == b.na &&
           a.aver == b.aver &&
           a.sign == b.sign &&
           a.rf == b.rf &&
           a.grad == b.grad &&
           a.enc == b.enc &&
           a.rtop == b.rtop &&
           a.rr == b.rr &&
           a.size == b.size
end

function _make_missing_std_row(current::NamedTuple, next::NamedTuple, nchan::Int)
    if _same_std_group_except_channel(current, next)
        missing_chan = current.chan + 1
        current.chan < next.chan || (missing_chan = 0)
        return merge(current, (chan=missing_chan, offset=current.offset + current.size,))
    elseif _is_missing_end_of_std_group(current, next, nchan)
        return merge(current, (chan=current.chan + 1, offset=current.offset + current.size,))
    elseif _is_missing_start_of_std_group(current, next, nchan)
        return merge(next, (chan=0, offset=current.offset + current.size,))
    end

    error("Could not reconstruct missing STD row")
end

function _is_missing_end_of_std_group(current::NamedTuple, next::NamedTuple, nchan::Int)
    return current.chan == nchan - 2 && next.chan == 0
end

function _is_missing_start_of_std_group(current::NamedTuple, next::NamedTuple, nchan::Int)
    return current.chan == nchan - 1 && next.chan == 1
end
