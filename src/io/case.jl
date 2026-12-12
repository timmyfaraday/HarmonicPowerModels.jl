################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - the case file reader, with named columns and text cells             #
################################################################################

export read_case

################################################################################
# The case: the input layer                                                    #
################################################################################
# A case is what a file says, before it is a network: a dictionary holding the
# name, the power base and every table as a vector of rows, each row a
# dictionary from column name to value. It is the one place where input data is
# a loosely shaped dictionary, on purpose: a case study edits its input here,
# e.g., merges bus couplers or writes zero-sequence stand-ins, and every such
# edit stays visible in its script. [`harmonic_data`](@ref) then turns the case
# into typed components, and nothing downstream reads the case again.

"the column names of the Matpower tables, in file order"
const _MATPOWER_COLUMNS = Dict{String,Vector{String}}(
    "bus"    => ["bus_i", "type", "Pd", "Qd", "Gs", "Bs", "area", "Vm", "Va",
                 "baseKV", "zone", "Vmax", "Vmin"],
    "gen"    => ["bus", "Pg", "Qg", "Qmax", "Qmin", "Vg", "mBase", "status",
                 "Pmax", "Pmin"],
    "branch" => ["fbus", "tbus", "r", "x", "b", "rateA", "rateB", "rateC",
                 "ratio", "angle", "status", "angmin", "angmax"],
)

"""
    read_case(path)

Read a Matpower case file into a case: a `Dict{String,Any}` holding `"name"`,
`"baseMVA"`, every scalar assignment `mpc.<key> = <value>` under `<key>`, and
every table `mpc.<table> = [ ... ]` under `<table>` as a vector of rows. A row is
a `Dict{String,Any}` from column name to value.

The columns of `bus`, `gen` and `branch` carry their Matpower names, see
`_MATPOWER_COLUMNS`. Any other table names its columns in a comment
`%column_names% <name> <name> ...` on the line before it, as PowerModels reads
them. Such a comment before `bus`, `gen` or `branch` names the columns that
follow the Matpower ones, or all columns when it names as many as the table
has. A row of `gencost` holds `model`, `startup`, `shutdown`, `ncost` and the
coefficients `cost`, highest order first, as Matpower writes them.

A cell is a number or a text in single quotes. Rows end at a `;` or a line
break, and a `%` outside quotes starts a comment.
"""
function read_case(path::AbstractString)
    isfile(path) || throw(ArgumentError("`$path` is not a file"))
    lines = split(read(path, String), '\n')

    case = Dict{String,Any}("name" => splitext(basename(path))[1], "baseMVA" => 100.0)
    names = nothing
    k = 1
    while k <= length(lines)
        line = lines[k]
        m = match(r"%\s*column_names%(.*)$", line)
        if m !== nothing
            names = String.(split(strip(m.captures[1])))
            k += 1
            continue
        end
        code = _strip_comment(line)
        m = match(r"function\s+\w+\s*=\s*(\w+)", code)
        if m !== nothing
            case["name"] = String(m.captures[1])
            k += 1
            continue
        end
        m = match(r"^\s*mpc\.([A-Za-z_]\w*)\s*=\s*\[(.*)$", code)
        if m !== nothing
            key  = String(m.captures[1])
            body = [String(m.captures[2])]
            while !occursin(']', _strip_comment(body[end])) && k < length(lines)
                k += 1
                push!(body, _strip_comment(lines[k]))
            end
            text = join(body, '\n')
            text = first(split(text, ']'))
            case[key] = _case_table(key, _case_cells(key, text), names)
            names = nothing
            k += 1
            continue
        end
        m = match(r"^\s*mpc\.([A-Za-z_]\w*)\s*=\s*(.+?)\s*;?\s*$", code)
        if m !== nothing
            key = String(m.captures[1])
            case[key] = _case_value(String(m.captures[2]))
        end
        names = nothing
        k += 1
    end

    haskey(case, "bus") || throw(ArgumentError("`$path` has no `mpc.bus` table"))
    haskey(case, "gen") || throw(ArgumentError("`$path` has no `mpc.gen` table"))
    case["baseMVA"] isa Real && case["baseMVA"] > 0 ||
        throw(ArgumentError("`$path` has a baseMVA that is not a positive number"))
    case["baseMVA"] = Float64(case["baseMVA"])

    return case
end

"`line` without its comment, i.e., cut at the first `%` outside single quotes"
function _strip_comment(line::AbstractString)
    quoted = false
    for (k, c) in pairs(line)
        c == '\'' && (quoted = !quoted)
        c == '%' && !quoted && return line[1:prevind(line, k)]
    end
    return line
end

"a scalar of a case: a number, a text in quotes, or the text as written"
function _case_value(text::AbstractString)
    s = strip(text)
    v = tryparse(Float64, s)
    v !== nothing && return v
    startswith(s, '\'') && endswith(s, '\'') && length(s) >= 2 && return String(s[2:end-1])
    return String(s)
end

"the rows of a table body, each a vector of cells, a cell a number or a text"
function _case_cells(key::AbstractString, text::AbstractString)
    rows   = Vector{Vector{Any}}()
    row    = Any[]
    token  = IOBuffer()
    quoted = false
    flush_token!() = begin
        s = String(take!(token))
        isempty(s) || push!(row, _case_value(s))
    end
    flush_row!() = begin
        flush_token!()
        isempty(row) || push!(rows, row)
        row = Any[]
    end
    for c in text
        if quoted
            write(token, c)
            c == '\'' && (quoted = false; flush_token!())
        elseif c == '\''
            flush_token!()
            write(token, c)
            quoted = true
        elseif c == ';' || c == '\n'
            flush_row!()
        elseif isspace(c) || c == ','
            flush_token!()
        else
            write(token, c)
        end
    end
    quoted && throw(ArgumentError("`mpc.$key` has a text cell without its closing quote"))
    flush_row!()

    ncol = isempty(rows) ? 0 : length(first(rows))
    all(length(r) == ncol for r in rows) ||
        throw(ArgumentError("`mpc.$key` has rows of unequal length, between $(minimum(length, rows)) and $(maximum(length, rows)) columns"))

    return rows
end

"a table as a vector of rows, each a dictionary from column name to value"
function _case_table(key::AbstractString, rows::Vector{Vector{Any}}, names)
    key == "gencost" && return [_gencost_row(r) for r in rows]
    isempty(rows) && return Dict{String,Any}[]

    ncol = length(first(rows))
    cols = _case_columns(key, ncol, names)
    return [Dict{String,Any}(cols[l] => r[l] for l in 1:ncol) for r in rows]
end

"the column names of a table of `ncol` columns, from Matpower and a `%column_names%` comment"
function _case_columns(key::AbstractString, ncol::Int, names)
    std = get(_MATPOWER_COLUMNS, key, String[])
    if names !== nothing
        length(names) == ncol && return names
        length(std) + length(names) == ncol && return [std; names]
        throw(ArgumentError("`mpc.$key` has $ncol columns, but its `%column_names%` comment names $(length(names))"))
    end
    ncol <= length(std) && return std[1:ncol]
    isempty(std) &&
        throw(ArgumentError("`mpc.$key` is not a Matpower table, name its columns in a `%column_names%` comment on the line before it"))
    throw(ArgumentError("`mpc.$key` has $ncol columns, $(ncol - length(std)) more than Matpower defines, name them in a `%column_names%` comment"))
end

"a row of `gencost`, with its coefficients as one vector"
function _gencost_row(r::Vector{Any})
    length(r) >= 4 || throw(ArgumentError("a row of `mpc.gencost` has fewer than four columns"))
    n = Int(r[4])
    4 + n <= length(r) ||
        throw(ArgumentError("a row of `mpc.gencost` announces $n coefficients but has room for $(length(r) - 4)"))
    return Dict{String,Any}("model" => r[1], "startup" => r[2], "shutdown" => r[3],
                            "ncost" => n, "cost" => Float64.(r[5:(4 + n)]))
end

"""
    _case_matrix(case, key)

The Matpower columns of table `key` of a case as the matrix NetworkModelBuilder's
reader takes. A column a row does not have is filled with its Matpower default.
"""
function _case_matrix(case::Dict{String,Any}, key::String)
    rows = get(case, key, Dict{String,Any}[])
    if key == "gencost"
        isempty(rows) && return nothing
        ncol = 4 + maximum(r["ncost"] for r in rows)
        M = zeros(Float64, length(rows), ncol)
        for (k, r) in enumerate(rows)
            M[k, 1:4] .= (r["model"], r["startup"], r["shutdown"], r["ncost"])
            M[k, 5:(4 + r["ncost"])] .= r["cost"]
        end
        return M
    end
    cols = _MATPOWER_COLUMNS[key]
    M = zeros(Float64, length(rows), length(cols))
    for (k, r) in enumerate(rows), (l, c) in enumerate(cols)
        M[k, l] = Float64(get(r, c, _matpower_default(key, c)))
    end
    return M
end

"the value Matpower takes for a column a row leaves out"
_matpower_default(::String, c::String) =
    c in ("angmin",) ? -360.0 : c in ("angmax",) ? 360.0 :
    c in ("Vmax",) ? 1.1 : c in ("Vmin",) ? 0.9 : c in ("zone",) ? 1.0 :
    c in ("status",) ? 1.0 : 0.0
