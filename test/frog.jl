import FBCModelTests: FROG
using GLPK

function mktemppath(path)
    mkpath(path)
    return mktempdir(path)
end

report_path = mktemppath(joinpath(datadir, "report-generated"))

FROG.generate_report(
    model_file["e_coli_core.xml"],
    report_dir = report_path,
    optimizer = GLPK.Optimizer,
)

@testset "Report generates expected files" begin
    @test isdir(report_path)
    @test isfile(joinpath(report_path, "metadata.json"))
    @test isfile(joinpath(report_path, "01_objective.tsv"))
    @test isfile(joinpath(report_path, "02_fva.tsv"))
    @test isfile(joinpath(report_path, "03_gene_deletion.tsv"))
    @test isfile(joinpath(report_path, "04_reaction_deletion.tsv"))

    FROG.compare_reports(report_path, joinpath(datadir, "report-ecoli-good"))
end

@testset "Report equality is reflexive" begin
    result = @testset CountTests "Same reports" begin
        FROG.compare_reports(report_path, report_path)
    end

    @test result.passes == 1135
    @test result.fails == 0
    @test result.errs == 0
end

@testset "Generated report looks as expected" begin
    result = @testset CountTests "Expected report" begin
        FROG.compare_reports(report_path, joinpath(datadir, "report-ecoli-good"))
    end

    @test result.passes == 1135
    @test result.fails == 0
    @test result.errs == 0
end

@testset "Broken report does not pass comparison" begin
    result = @testset CountTests "Different reports" begin
        FROG.compare_reports(
            joinpath(datadir, "report-ecoli-good"),
            joinpath(datadir, "report-ecoli-damaged"),
        )
    end

    @test result.passes == 1118
    @test result.fails == 17
    @test result.errs == 0
end

outcome(a, b) =
    let warnings = String[]
        ts = @testset "Comparison of $a and $b" begin
            FROG.compare_reports(a, b; warnings)
        end
        FROG.comparison_outcome(ts, warnings)
    end

@testset "Reports of infeasible models" begin
    infeasible_file = joinpath(datadir, "e_coli_core_infeasible-generated.xml")
    # TODO tech debt: use SBML.jl
    write(
        infeasible_file,
        replace(
            read(model_file["e_coli_core.xml"], String),
            "\"R_ATPM_lower_bound\" value=\"8.39\"" => "\"R_ATPM_lower_bound\" value=\"500\"",
        ),
    )
    infeasible_path = mktemppath(joinpath(datadir, "report-infeasible-generated"))
    FROG.generate_report(
        infeasible_file,
        report_dir = infeasible_path,
        optimizer = GLPK.Optimizer,
    )

    tsv(f) = readlines(joinpath(infeasible_path, f))
    @test tsv("01_objective.tsv")[2] == "$(basename(infeasible_file))\tobj\tinfeasible\t"
    @test length(tsv("02_fva.tsv")) == 1
    @test length(tsv("03_gene_deletion.tsv")) == 1 + 137
    @test length(tsv("04_reaction_deletion.tsv")) == 1 + 95

    @test outcome(infeasible_path, infeasible_path) == "FROG reproducible"
end

@testset "Metadata can be generated for optimizers with attributes" begin
    md = FROG.ReportGenerators.generate_metadata(
        model_file["e_coli_core.xml"],
        optimizer = FROG.ReportGenerators.JuMP.optimizer_with_attributes(
            GLPK.Optimizer,
            "tm_lim" => 60000,
        ),
    )
    @test md["software"]["solver"]["name"] == "GLPK"
end

@testset "Comparison outcomes" begin
    @test outcome(report_path, report_path) == "FROG reproducible"

    modified_path = mktemppath(joinpath(datadir, "report-modified-generated"))
    cp(report_path, modified_path, force = true)
    # TODO tech debt: use writedlm() or such
    modify_pgi_fva!(col, val) =
        let fn = joinpath(modified_path, "02_fva.tsv")
            rows = split.(readlines(fn), '\t')
            row = only(filter(r -> r[3] == "R_PGI", rows))
            row[col] = val
            write(fn, join(join.(rows, '\t'), '\n') * '\n')
        end

    # a variability bound missing in one of the reports is a warning
    modify_pgi_fva!(6, "")
    @test outcome(report_path, modified_path) == "FROG reproducible with warnings"

    # reference flux outside of the variability range of its own report is an error
    modify_pgi_fva!(4, "100.0")
    result = @testset CountTests "Reference flux out of range" begin
        FROG.compare_reports(modified_path, modified_path)
    end
    @test result.fails == 4 # 2 cross-report and 2 own-report range checks
end
