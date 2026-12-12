################################################################################
# HarmonicPowerModels.jl                                                       #
# Steady-state power system optimization with power harmonics.                 #
# See http://github.com/timmyfaraday/HarmonicPowerModels.jl                    #
################################################################################
# Authors: Tom Van Acker                                                       #
################################################################################
# Copied from NetworkModelBuilder.jl 3520cef (its v0.17.0):                    #
#   src/io/common.jl                                                           #
################################################################################
# Changelog:                                                                   #
# v0.4.0 - copied from NetworkModelBuilder.jl 3520cef                          #
################################################################################

################################################################################
# File input                                                                   #
################################################################################

"""
    parse_file(path)

Parse a network into a [`NetworkData`](@ref), choosing the reader from what
`path` is.

| path                | reader                       |
|:--------------------|:-----------------------------|
| a `.m` file         | [`parse_matpower`](@ref)     |
| a directory         | [`parse_arrow`](@ref)        |

A directory is a network held as [tables](@ref "Tabular input"), one Arrow file
per table, and reading one needs the Arrow package loaded — see
[`parse_arrow`](@ref).
"""
function parse_file(path::AbstractString)
    isdir(path) && return parse_arrow(path)

    ext = lowercase(splitext(path)[2])
    ext == ".m" && return parse_matpower(path)

    throw(ArgumentError("no reader is available for a `$ext` file"))
end

"""
    parse_arrow(dir; kwargs...)

Read a network held as Arrow files in `dir` and build a [`NetworkData`](@ref).

The directory holds one file per table of [`parse_tables`](@ref), which is also
where the columns are described:

| file              | required |
|:------------------|:---------|
| `node.arrow`      | yes      |
| `edge.arrow`      | yes      |
| `unit.arrow`      | yes      |
| `profile.arrow`   | no       |
| `dimension.arrow` | no       |

Keywords are passed to [`parse_tables`](@ref).

!!! note "Arrow is a weak dependency"
    This package does not depend on Arrow: reading one file format should not
    put a compression codec and a time-zone database into every install that
    never reads one. The method arrives with an extension, so `using Arrow`
    somewhere in the session is what switches it on.

    Nothing else is gated. [`parse_tables`](@ref) reads an `Arrow.Table`, a
    `DataFrame` or a `NamedTuple` of vectors without any of this, since a table
    is anything whose columns can be reached by name.
"""
function parse_arrow(args...; kwargs...)
    throw(ArgumentError("reading Arrow needs the Arrow package: run `using Arrow` " *
                        "and try again. `parse_tables` takes an `Arrow.Table`, a " *
                        "`DataFrame` or a `NamedTuple` of vectors without it."))
end

"""
    parse_zorba(dir; kwargs...)

Read a Zorba study held as Arrow files in `dir` and build a
[`NetworkData`](@ref).

The directory holds one file per table of the keyword form of
[`parse_zorba`](@ref), which is also where the columns are described:

| file                 | required |
|:---------------------|:---------|
| `grid.arrow`         | yes      |
| `net_position.arrow` | yes      |
| `hvdc.arrow`         | no       |
| `outage.arrow`       | no       |

The settings are keywords, not files: they are the arguments of a *run* rather
than the description of a grid, and Zorba passes them the same way.

Needs the Arrow package loaded, see [`parse_arrow`](@ref) for why.
"""
function parse_zorba(args...; kwargs...)
    throw(ArgumentError("reading Arrow needs the Arrow package: run `using Arrow` and " *
                        "try again. The keyword form of `parse_zorba` takes an " *
                        "`Arrow.Table`, a `DataFrame` or a `NamedTuple` of vectors " *
                        "without it."))
end

"""
    write_zorba(dir, tables)

Write what [`zorba_tables`](@ref) returned to `dir`, one Arrow file per table:
`grid_flows.arrow` and `pst_dispatch.arrow`. Returns the paths written.

The other half of the hand-off. Zorba reads the two files into polars and passes
them to `GfOverloadSchema` and `PstDispatchSchema`, which is where the column
names and the types this package writes are decided.

Needs the Arrow package loaded, see [`parse_arrow`](@ref) for why.
"""
function write_zorba(args...; kwargs...)
    throw(ArgumentError("writing Arrow needs the Arrow package: run `using Arrow` and " *
                        "try again. `zorba_tables` returns plain columns without it."))
end

"""
    write_security_tables(dir, tables)

Write what [`security_tables`](@ref) returned to `dir`, one Parquet file per
table: `frank_safe_borders.parquet`, `nm1_max_flows.parquet` and
`nm1_min_flows.parquet` — a specific dashboard's own nm1 output names, adopted
directly so this can be plugged into it with no relabelling. Returns the paths
written.

A caller that wants different file names reads the table it wants under its
own, e.g. `write_security_tables(dir, (; flows = tables.frank_safe_borders))`.

Needs the Parquet2 package loaded: run `using Parquet2` and try again.
"""
function write_security_tables(args...; kwargs...)
    throw(ArgumentError("writing Parquet needs the Parquet2 package: run `using Parquet2` " *
                        "and try again. `security_tables` returns plain columns without it."))
end
