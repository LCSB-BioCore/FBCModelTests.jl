
"""
    module ReportGenerators

Functions for generating FROG report data and metadata file contents.
"""
module ReportGenerators

using ..FROG: FROGReactionReport, FROGObjectiveReport, FROGMetadata, FROGReportData

using ...FBCModelTests: FBCMT_VERSION

using COBREXA
using JuMP
using Dates
using Distributed
using DocStringExtensions
using MD5
using SBML
using SHA
using SparseArrays
using Test

import InteractiveUtils

"""
$(TYPEDEF)

# Fields
$(TYPEDFIELDS)
"""
struct ResetObjective <: ModelWrapper
    model::MetabolicModel
    objective::SparseVec
end

COBREXA.unwrap_model(x::ResetObjective) = x.model
COBREXA.objective(x::ResetObjective) = x.objective

get_objective(m::SBMLModel, objective::String) =
    let ds = Dict(keys(m.sbml.reactions) .=> SBML.fbc_flux_objective(m.sbml, objective))
        sparse([ds[rid] for rid in reactions(m)])
    end

"""
$(TYPEDSIGNATURES)

Generate a [`FROGObjectiveReport`](@ref) containing the reproducibility data
for a single objective in the SBML model.
"""
function frog_objective_report(
    sbml_model::SBMLModel,
    objective::Maybe{String} = nothing;
    optimizer,
    modifications = [],
    workers = [Distributed.myid()],
    fraction_optimum = 1.0,
)::FROGObjectiveReport
    @info "Creating report for objective $objective ..."
    # this prevents the default SBMLModel fireworks in case there's multiple objectives
    model =
        isnothing(objective) ? sbml_model :
        ResetObjective(sbml_model, get_objective(sbml_model, objective))

    # run the first FBA
    @info "Finding model objective value ..."
    solved_model = flux_balance_analysis(model, optimizer; modifications)
    # FROG spec §"Reaction deletion report file" requires an entry for each
    # reaction even if the objective is infeasible, so the reactions must stay
    # listed with missing fluxes (FVA rows are skipped in `save_report`)
    fbas = something(flux_vector(model, solved_model), fill(nothing, n_reactions(model)))
    optobj = solved_objective_value(solved_model)

    fvas = if isnothing(optobj)
        @warn "Model does not have a feasible solution, skipping FVA."
        # TODO tech debt: this very much looks like conflating a failure of
        # solving all FVAs with a failure of solving the base model. The
        # situation is luckily distinguished by missing the actual objective
        # value, but that ain't great. Better data structure would be great.
        fill(nothing, n_reactions(model), 2)
    else
        @info "Optimal solution found." optobj
        @info "Calculating model variability ..."
        flux_variability_analysis(
            model,
            optimizer;
            bounds = objective_bounds(fraction_optimum),
            optimal_objective_value = optobj,
            workers = workers,
            modifications,
        )
    end

    @info "Calculating gene knockouts ..."
    gids = genes(model)
    gs = if isempty(gids)
        @info "Model has no genes"
        zeros(0)
    else
        screen(
            model,
            args = tuple.(gids),
            analysis = (m, gene) -> solved_objective_value(
                flux_balance_analysis(
                    m,
                    optimizer,
                    modifications = vcat(modifications, knockout(gene)),
                ),
            ),
            workers = workers,
        )
    end

    @info "Calculating reaction knockouts ..."
    rids = reactions(model)
    rs = screen(
        model,
        args = tuple.(rids),
        analysis = (m, rid) -> solved_objective_value(
            flux_balance_analysis(
                m,
                optimizer,
                modifications = vcat(
                    modifications,
                    change_constraint(rid, lb = 0.0, ub = 0.0),
                ),
            ),
        ),
        workers = workers,
    )

    @info "Objective $objective done."
    return FROGObjectiveReport(
        optimum = optobj,
        reactions = Dict(
            rid => FROGReactionReport(
                objective_flux = fba,
                fraction_optimum = fraction_optimum,
                variability_min = fvarow[1],
                variability_max = fvarow[2],
                deletion = ko,
            ) for (rid, fba, fvarow, ko) in zip(rids, fbas, eachrow(fvas), rs)
        ),
        gene_deletions = Dict(gids .=> gs),
    )
end

"""
$(TYPEDSIGNATURES)

Generate [`FROGReportData`](@ref) for a model.
"""
generate_report_data(model::SBMLModel; kwargs...) =
    isempty(model.sbml.objectives) ?
    Dict("obj" => frog_objective_report(model; kwargs...)) :
    Dict([
        objective => frog_objective_report(model, objective; kwargs...) for
        (objective, _) in model.sbml.objectives
    ])

"""
$(TYPEDSIGNATURES)
"""
generate_metadata(filename::String; optimizer, basefilename::String = basename(filename)) =
    FROGMetadata(
        "frog_version" => "0.1.4",
        "frog_date" => string(Dates.today()),
        "model_filename" => basefilename,
        "model_md5" => bytes2hex(open(md5, filename, "r")),
        "model_sha256" => bytes2hex(open(sha256, filename, "r")),
        "environment" => begin
            x = IOBuffer()
            InteractiveUtils.versioninfo(x)
            replace(String(take!(x)), r"\n *" => " ")
        end,
        "software" => Dict(
            "frog" => Dict(
                "name" => "FBCModelTests.jl",
                "version" => string(FBCMT_VERSION),
                "url" => "https://github.com/LCSB-BioCore/FBCModelTests.jl",
            ),
            "toolbox" => Dict(
                "name" => "COBREXA.jl",
                "version" => string(COBREXA_VERSION),
                "url" => "https://github.com/LCSB-BioCore/COBREXA.jl",
            ),
            # `instantiate` also accepts `JuMP.optimizer_with_attributes(...)`,
            # which is accepted by the analysis functions as well
            "solver" => Dict(
                "name" => COBREXA.JuMP.MOI.get(
                    COBREXA.JuMP.MOI.instantiate(optimizer),
                    COBREXA.JuMP.MOI.SolverName(),
                ),
                "version" => COBREXA.JuMP.MOI.get(
                    COBREXA.JuMP.MOI.instantiate(optimizer),
                    COBREXA.JuMP.MOI.SolverVersion(),
                ),
            ),
        ),
    )

end

"""
    module ReportTests

Function for testing the compatibility of FROG report data.
"""
module ReportTests

using ..FROG: FROGReportData, FROGMetadata
using ...FBCModelTests: test_dicts, @atest

using Test, DocStringExtensions

# comparison failures that FROG classifies as warnings are logged and collected,
# so that the comparison outcome can be summarized
function frog_warning(warnings::Vector{String}, msg::String)
    @warn msg
    push!(warnings, msg)
end

"""
$(TYPEDSIGNATURES)
"""
function test_report_compatibility(
    a::FROGReportData,
    b::FROGReportData;
    absolute_tolerance = 1e-6,
    relative_tolerance = 1e-4,
    warnings::Vector{String} = String[],
)
    intol(a, b) =
        (isnothing(a) && isnothing(b)) || (
            !isnothing(a) &&
            !isnothing(b) &&
            abs(a - b) < absolute_tolerance + relative_tolerance * max(abs(a), abs(b))
        )

    # a variability bound missing in only one report (see below) leaves the
    # range open on that side
    invar(a, min, max) =
        all(isnothing.((a, min, max))) || (
            !isnothing(a) &&
            !(isnothing(min) && isnothing(max)) &&
            (
                intol(a, min) ||
                intol(a, max) ||
                (something(min, -Inf) <= a && a <= something(max, Inf))
            )
        )

    # FROG spec §"Compound termination status of reaction minimization and
    # maximization": the variability status is optimal if any bound was found
    fvastatus(r) = !(isnothing(r.variability_min) && isnothing(r.variability_max))

    test_dicts(
        (objid, a, b) -> begin
            @testset "Objective $objid" begin
                @atest intol(a.optimum, b.optimum) "objective values are the same"
                @testset "Reactions" begin
                    test_dicts(
                        (rid, a, b) -> begin
                            for (x, y, bound) in [
                                (a.variability_min, b.variability_min, "lower"),
                                (a.variability_max, b.variability_max, "upper"),
                            ]
                                # FROG spec §"Tabular report data comparison": all numeric
                                # fields are optional, and Tab. "Reporting severities" makes
                                # a reproducible value missing in one report a warning
                                # (status mismatches still fail on the other bound)
                                if fvastatus(a) && fvastatus(b) && isnothing(x) != isnothing(y)
                                    frog_warning(
                                        warnings,
                                        "$bound variability bound of $rid is missing in one of the reports $((x, y))",
                                    )
                                else
                                    @atest intol(x, y) "$bound variability bound of $rid matches"
                                end
                            end
                            @atest invar(
                                a.objective_flux,
                                b.variability_min,
                                b.variability_max,
                            ) "flux through $rid ($(a.objective_flux)) is in variability range $((b.variability_min, b.variability_max))"
                            @atest invar(
                                b.objective_flux,
                                a.variability_min,
                                a.variability_max,
                            ) "flux through $rid ($(b.objective_flux)) is in variability range $((a.variability_min,a.variability_max))"
                            # FROG spec §"Comparing reference flux solutions": each
                            # reference flux must also be in its own report's range
                            @atest invar(
                                a.objective_flux,
                                a.variability_min,
                                a.variability_max,
                            ) "flux through $rid ($(a.objective_flux)) is in its own variability range $((a.variability_min, a.variability_max))"
                            @atest invar(
                                b.objective_flux,
                                b.variability_min,
                                b.variability_max,
                            ) "flux through $rid ($(b.objective_flux)) is in its own variability range $((b.variability_min, b.variability_max))"
                            # FROG spec §"Tabular report data comparison" compares
                            # fraction_optimum exactly; `isequal` also matches the NaN
                            # that `load_report` uses when there are no FVA rows
                            @atest isapprox(a.fraction_optimum, b.fraction_optimum) "optimum fraction at $rid is the same"
                            @atest intol(a.deletion, b.deletion) "deletion of reaction $rid gives the same objective value"
                        end,
                        a.reactions,
                        b.reactions,
                    )
                end
                @testset "Gene deletions" begin
                    test_dicts(
                        (gid, a, b) -> begin
                            @atest intol(a, b) "deletion of gene $gid gives the same objective value"
                        end,
                        a.gene_deletions,
                        b.gene_deletions,
                    )
                end
            end
        end,
        a,
        b,
    )
end

"""
$(TYPEDSIGNATURES)
"""
function test_metadata_compatibility(
    a::FROGMetadata,
    b::FROGMetadata;
    warnings::Vector{String} = String[],
)
    for k in ["model_filename", "model_md5"]
        @atest haskey(a, k) "$k is present in metadata"
        @atest haskey(b, k) "$k is present in metadata"
    end

    # FROG spec Tab. "Comparison semantics of the FROG metadata file": these
    # are consistent values, so differences are warnings (or information if
    # the value is present in only one report)
    for k in
        ["frog_version", "model_filename", "model_md5", "model_sha256", "model_version"]
        if haskey(a, k) && haskey(b, k)
            a[k] == b[k] || frog_warning(warnings, "$k does not match $((a[k], b[k]))")
        elseif haskey(a, k) || haskey(b, k)
            @info "$k is present in only one of the reports"
        end
    end
end

end
