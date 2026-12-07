"""
    Provenance

Helpers that record how a result was produced (for reproducibility and reports): code version
(git), Julia and package versions, file checksums and the settings structs, written as TOML.

- [`environment_info`](@ref): `run` (timestamp in UTC), `git` and `environment` sections of a build / run log;
- [`struct_to_dict`](@ref), [`to_toml_value`](@ref): settings structs → TOML-compatible values;
- [`file_entry`](@ref): path (relative to the repository), size and SHA-256 of a file;
- [`toml_string`](@ref), [`write_build_info`](@ref): TOML text / file of such a `Dict`.
"""
module Provenance

    export environment_info,
        struct_to_dict,
        to_toml_value,
        file_entry,
        file_sha256,
        toml_string,
        write_build_info

    using TOML, SHA, Dates
    using ..Paths: PROJECT_ROOT

    """
    to_toml_value(x)

    Value that `TOML.print` can write: `Symbol` and other types → `String`, `nothing` → `"nothing"`
    (TOML has no null), tuples and vectors → vectors, `Dict` / `NamedTuple` → `Dict{String}`.
    Structs are not expanded (use [`struct_to_dict`](@ref)), they are written with `string(x)`.
    """
    to_toml_value(x::Bool) = x
    to_toml_value(x::Integer) = Int64(x)
    to_toml_value(x::AbstractFloat) = Float64(x)
    to_toml_value(x::AbstractString) = String(x)
    to_toml_value(x::Dates.TimeType) = x
    to_toml_value(::Nothing) = "nothing"
    to_toml_value(x::Symbol) = string(x)
    to_toml_value(x::Union{Tuple,AbstractVector}) = [to_toml_value(v) for v in x]
    to_toml_value(x::AbstractDict) = Dict{String,Any}(string(k) => to_toml_value(v) for (k, v) in x)
    to_toml_value(x::NamedTuple) = Dict{String,Any}(string(k) => to_toml_value(v) for (k, v) in pairs(x))
    to_toml_value(x) = string(x)

    """
    struct_to_dict(x) -> Dict{String,Any}

    All fields of the struct `x` (e.g. `PressureDistribution`, `LiverPressures`), with
    [`to_toml_value`](@ref) values. New fields are included without changes here.
    """
    struct_to_dict(x) =
        Dict{String,Any}(string(f) => to_toml_value(getfield(x, f)) for f in fieldnames(typeof(x)))

    """
    file_sha256(path) -> String

    SHA-256 of the file at `path` (hex).
    """
    file_sha256(path::AbstractString) = bytes2hex(open(sha256, path))

    """
    project_path(path) -> String

    `path` relative to the repository root if it is inside the repository, otherwise absolute.
    """
    function project_path(path::AbstractString)
        p = abspath(path)
        return startswith(p, PROJECT_ROOT) ? relpath(p, PROJECT_ROOT) : p
    end

    """
    file_entry(path) -> Dict{String,Any}

    `path` (relative to the repository root, see `project_path`), `bytes` and `sha256` of a file,
    or `missing = true` if it does not exist.
    """
    function file_entry(path::AbstractString)
        entry = Dict{String,Any}("path" => project_path(path))
        if isfile(path)
            entry["bytes"] = filesize(path)
            entry["sha256"] = file_sha256(path)
        else
            entry["missing"] = true
        end
        return entry
    end

    """
    git_info(dir = PROJECT_ROOT) -> Dict{String,Any}

    Commit, branch and `dirty` (uncommitted changes in tracked files, with their list in
    `changed_files`) of the repository in `dir`; `available = false` if git can't be run.
    """
    function git_info(dir::AbstractString = PROJECT_ROOT)
        git(args...) = readchomp(`git -C $dir $args`)
        try
            changed = filter(!isempty, split(git("status", "--porcelain", "--untracked-files=no"), '\n'))
            info = Dict{String,Any}(
                "available" => true,
                "commit" => git("rev-parse", "HEAD"),
                "branch" => git("rev-parse", "--abbrev-ref", "HEAD"),
                "dirty" => !isempty(changed),
            )
            isempty(changed) || (info["changed_files"] = String.(strip.(changed)))
            return info
        catch
            return Dict{String,Any}("available" => false)
        end
    end

    """
    environment_info() -> Dict{String,Any}

    Sections `run` (time, host, Julia and `VascularTrees` versions, threads, script), `git`
    (see [`git_info`](@ref)) and `environment` (SHA-256 of `Project.toml` and `Manifest.toml`).
    """
    function environment_info()
        project = joinpath(PROJECT_ROOT, "Project.toml")
        return Dict{String,Any}(
            "run" => Dict{String,Any}(
                # UTC: TOML.print writes DateTime with the suffix Z
                "timestamp" => round(now(UTC), Second),
                "hostname" => gethostname(),
                "julia_version" => string(VERSION),
                "package_version" => get(TOML.parsefile(project), "version", "unknown"),
                "threads" => Threads.nthreads(),
                "program_file" => isempty(PROGRAM_FILE) ? "REPL" : project_path(PROGRAM_FILE),
            ),
            "git" => git_info(),
            "environment" => Dict{String,Any}(
                "project" => file_entry(project),
                "manifest" => file_entry(joinpath(PROJECT_ROOT, "Manifest.toml")),
            ),
        )
    end

    """
    toml_string(dict) -> String

    `dict` as TOML text (keys sorted, so that files of different runs can be diffed).
    """
    toml_string(dict::AbstractDict) = sprint(io -> TOML.print(io, dict; sorted = true))

    """
    write_build_info(path, dict; what = "build") -> path

    Write `dict` as TOML to `path` (folder created if needed). `what` names the logged process in
    the header comment and the log message (e.g. `"build"`, `"simulation run"`).
    """
    function write_build_info(path::AbstractString, dict::AbstractDict; what::AbstractString = "build")
        mkpath(dirname(path))
        open(path, "w") do io
            println(io, "# Written by VascularTrees: settings, inputs and code version of this $(what)")
            TOML.print(io, dict; sorted = true)
        end
        @info "Info of the $(what) written to $(path)"
        return path
    end
end
