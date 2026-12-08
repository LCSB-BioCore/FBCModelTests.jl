
"""
$(TYPEDSIGNATURES)

A complete function for one-shot generation of FROG reports. Use
[`ReportGenerators.generate_report_data`](@ref),
[`ReportGenerators.generate_metadata`](@ref) and
[`ReportIO.save_report`](@ref) for finer control of the process.
"""
function generate_report(
    filename::String;
    report_dir::String,
    optimizer,
    modifications = [],
    workers = [Distributed.myid()],
    basefilename::String = basename(filename),
)
    m = SBMLModel(readSBML(filename, throw_severities = ["Fatal"]))
    @info "Generating FROG report for $filename ..."
    r = ReportGenerators.generate_report_data(m; optimizer, modifications, workers)

    @info "Generating metadata for $filename ..."
    metadata = ReportGenerators.generate_metadata(filename; optimizer, basefilename)

    @info "Writing output to $report_dir ..."
    ReportIO.save_report(r, metadata; report_dir, basefilename)

    @info "FROG report done for $filename."
end

"""
$(TYPEDSIGNATURES)

A simple wrapper for comparing 2 previously generated reports in their
respective directories. Additional arguments are fowarded to
[`ReportTests.test_report_compatibility`](@ref). Comparison warnings are
collected in `warnings`.
"""
function compare_reports(
    report_dir_a::String,
    report_dir_b::String;
    warnings::Vector{String} = String[],
    kwargs...,
)
    a = ReportIO.load_report(report_dir_a)
    b = ReportIO.load_report(report_dir_b)

    @testset "Metadata" begin
        ReportTests.test_metadata_compatibility(a.metadata, b.metadata; warnings)
    end
    @testset "Objectives and solution values" begin
        ReportTests.test_report_compatibility(a.report, b.report; warnings, kwargs...)
    end
    nothing
end

"""
$(TYPEDSIGNATURES)

Like [`compare_reports`](@ref), but with a specific testset settings that
provide better user-facing reports. The comparison outcome (see
[`comparison_outcome`](@ref)) is logged; if this is not run within another
test set, failed tests cause an exception (after the outcome is logged).
"""
function compare_reports_toplevel(report_dir_a::String, report_dir_b::String; kwargs...)
    warnings = String[]
    ts = try
        @testset QuietTestSet "Comparison of FROG reports $report_dir_a and $report_dir_b" begin
            compare_reports(report_dir_a, report_dir_b; warnings, kwargs...)
        end
    catch e
        e isa Test.TestSetException && @info "FROG comparison outcome: Not reproducible"
        rethrow()
    end
    outcome = comparison_outcome(ts, warnings)
    @info "FROG comparison outcome: $outcome" n_warnings = length(warnings)
    return ts
end

# FROG spec §"Comparison methods": the outcome is given by the maximum message
# severity (failed tests are errors)
"""
$(TYPEDSIGNATURES)

Summarize the outcome of a comparison from the finished test set `ts` and the
`warnings` collected by [`compare_reports`](@ref), as one of `"FROG
reproducible"`, `"FROG reproducible with warnings"` and `"Not reproducible"`.
"""
comparison_outcome(ts::Test.DefaultTestSet, warnings::Vector{String}) =
    has_failures(ts) ? "Not reproducible" :
    isempty(warnings) ? "FROG reproducible" : "FROG reproducible with warnings"

has_failures(::Test.Result) = false
has_failures(::Union{Test.Fail,Test.Error}) = true
has_failures(ts::Test.DefaultTestSet) = any(has_failures, ts.results)
