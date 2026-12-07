"""
    LogUtils

Log formatting of VascularTrees: color-blind friendly colors of the log prefixes
(`log_metafmt`, set as the global logger by `setup_logging` in the run scripts).
"""
module LogUtils
    export log_metafmt,
        setup_logging

    # Logging is not a dependency of the package; its log levels and loggers are in Base
    using Base.CoreLogging:
        Info,
        Warn,
        Error,
        ConsoleLogger,
        global_logger

    """
        log_metafmt(level, _module, group, id, file, line)

    Prefix of the log messages: color-blind friendly colors (256-color codes closest to the
    Okabe-Ito palette; the level is also written as text) and the source location
    (`@ module file:line`) only for warnings and errors.
    """
    function log_metafmt(level, _module, group, id, file, line)
        color = level < Info ? 245 :   # Debug: grey
                level < Warn ? 74  :   # Info: sky blue
                level < Error ? 178 :  # Warning: orange
                166                    # Error: vermillion
        prefix = (level == Warn ? "Warning" : string(level)) * ":"
        suffix = level < Warn ? "" :
                "@ $(_module) $(file === nothing ? "" : Base.contractuser(file)):$(line)"
        return color, prefix, suffix
    end

    """
        setup_logging(; debug = false) -> previous logger

    Set the global logger to a `ConsoleLogger` with [`log_metafmt`](@ref); `debug = true` also
    shows the Debug-level messages of VascularTrees (e.g. per subsystem of a simulation).

    Called explicitly in the run scripts, not when the package is loaded: it replaces the logger
    of the whole session (REPL, VS Code, tests).
    """
    function setup_logging(; debug::Bool = false)
        debug && (ENV["JULIA_DEBUG"] = "VascularTrees")
        return global_logger(ConsoleLogger(stderr; meta_formatter = log_metafmt))
    end

end
