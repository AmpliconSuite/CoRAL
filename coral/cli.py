import logging
import os
import pathlib
from typing import Annotated, Any, Literal, Optional

import colorama
import typer
from click.core import ParameterSource

from coral import (
    core_types,
    cycle2bed,
    cycle_decomposition,
    datatypes,
    global_state,
    hsr,
    output,
    plot_amplicons,
    plot_cn,
    summary,
)
from coral.breakpoint import infer_breakpoint_graph
from coral.breakpoint.parse_graph import (
    get_all_graphs_from_dir,
    parse_breakpoint_graph,
)
from coral.cnv_seed import run_seeding
from coral.core_utils import (
    build_chr_sizes_from_bam,
    get_reconstruction_paths_from_shared_dir,
)
from coral.datatypes import CycleDecompOptions, OutputPCOptions, Solver
from coral.output import cycle_output
from coral.scoring import score_simulation
from coral.version import get_coral_version

colorama.init()
coral_app = typer.Typer(
    help="Long-read amplicon reconstruction pipeline and associated utilities.",
    pretty_exceptions_show_locals=False,  # Prints all local variables in the
    # error traceback, which is typically kind of insane with WGS data
    context_settings={"help_option_names": ["-h", "--help"]},
)
logger = logging.getLogger(__name__)


def version_callback(value: bool) -> None:
    if value:
        typer.echo(f"CoRAL {get_coral_version()}")
        raise typer.Exit()


def validate_font_size_multiplier(value: float) -> float:
    try:
        plot_amplicons.get_gene_font_size(
            value,
            plot_amplicons.DEFAULT_PLOT_FONT_SIZE,
        )
    except ValueError as exc:
        raise typer.BadParameter(str(exc)) from exc
    return value


def resolve_gene_fontsize(
    ctx: typer.Context,
    gene_fontsize: float,
) -> float:
    """Apply CLI precedence between global and gene-specific font options."""
    font_size_was_provided = (
        ctx.get_parameter_source("font_size") is ParameterSource.COMMANDLINE
    )
    gene_fontsize_was_provided = (
        ctx.get_parameter_source("gene_fontsize") is ParameterSource.COMMANDLINE
    )
    if not font_size_was_provided:
        return gene_fontsize
    if gene_fontsize_was_provided:
        typer.secho(
            "Warning: both --font-size and --gene-fontsize were provided. "
            "--font-size controls all plot text, so --gene-fontsize will be "
            "ignored.",
            fg=typer.colors.YELLOW,
            err=True,
        )
    return plot_amplicons.DEFAULT_GENE_FONT_SIZE


def setup_logging(log_filename: pathlib.Path, *, verbose: bool) -> None:
    """Configure the single run log file.

    At the default (non-verbose) level only INFO and above are written, which
    keeps logs to a few MB. `--debug` additionally emits the per-read and
    per-edge DEBUG records, which are typically 10-50x larger but are what we
    need to diagnose a bug report.
    """
    logging.basicConfig(
        filename=log_filename,
        filemode="w+",
        level=logging.DEBUG if verbose else logging.INFO,
        format="%(asctime)s:%(levelname)-4s [%(filename)s:%(lineno)d] %(message)s",
    )
    logger.info(f"CoRAL version {get_coral_version()}")


def run_plot_amplicon(*args: Any, **kwargs: Any) -> None:
    """Translate plotting option errors into concise CLI validation errors."""
    try:
        plot_amplicons.plot_amplicon(*args, **kwargs)
    except ValueError as exc:
        raise typer.BadParameter(str(exc)) from exc


def warn_if_genes_may_be_sampled(
    ref: core_types.ReferenceGenome,
    refgene_file: pathlib.Path | None,
    gene_subset_list: list[str],
    gene_subset_file: pathlib.Path | None,
    *,
    hide_genes: bool,
    bushman_genes: bool,
) -> None:
    """Explain gene sampling once per command, unless the user chose genes."""
    has_genes = not hide_genes and (
        refgene_file is not None or ref != core_types.ReferenceGenome.other
    )
    has_gene_subset = bool(
        bushman_genes
        or gene_subset_list
        or (
            gene_subset_file is not None
            and plot_amplicons.parse_gene_subset_file(gene_subset_file)
        )
    )
    if not has_genes or has_gene_subset:
        return
    typer.secho(
        "Warning: no gene subset was given, so genes will be randomly sampled "
        "where their labels are too crowded to read, with priority given to "
        "known cancer genes (Bushman list). To choose the genes shown, use "
        "--gene-subset-list, --gene-subset-file or --bushman-genes.",
        fg=typer.colors.YELLOW,
        err=True,
    )


def warn_if_not_using_gurobi(solver: Solver) -> None:
    """Report a non-Gurobi solver once at command startup."""
    if solver == Solver.GUROBI:
        return
    message = (
        f"Using {solver.value} for cycle decomposition; Gurobi will not be used. "
        "To use Gurobi, select --solver gurobi_direct and configure a valid "
        "Gurobi license."
    )
    typer.secho(f"WARNING: {message}", fg=typer.colors.YELLOW, err=True)
    logger.warning(message)


def validate_cns_file(cns_file: typer.FileText) -> typer.FileText:
    cns_filename = cns_file.name
    if cns_filename.endswith((".bed", ".cns")):
        return cns_file
    raise typer.BadParameter(
        "Invalid cn-seg file format! (Only .bed and .cns formats are supported.)"
    )


# Note: typer.Arguments are required, typer.Options are optional
BamArg = Annotated[
    Optional[pathlib.Path],
    typer.Option(help="Sorted indexed (long read) bam file."),
]
CnvSeedArg = Annotated[
    typer.FileText, typer.Option(help="Bed file of CNV seed intervals.")
]
CnSegArg = Annotated[
    typer.FileText,
    typer.Option(
        help="Long read segmented whole genome CN calls (.bed or CNVkit .cns file).",
        callback=validate_cns_file,
    ),
]
OutputPrefixArg = Annotated[str, typer.Option(help="Prefix of output files.")]
ReconstructLogArg = Annotated[
    Optional[pathlib.Path],
    typer.Option(
        help="Name of the main *.log file, which can be used to trace the status "
        "of reconstruct run(s)."
    ),
]
VerboseFlag = Annotated[
    bool,
    typer.Option(
        "--debug",
        "-d",
        help="Emit full debug output to the log file (10-50x larger). "
        "Intended for diagnosing issues. ",
    ),
]
CacheReadsFlag = Annotated[
    bool,
    typer.Option(
        "--cache-reads",
        help="Cache the chimeric reads fetched from the BAM to a *.pickle "
        "file next to the other output, which can exceed 1GB. A later run "
        "with the same --output-prefix and this flag reuses that cache and "
        "skips the BAM scan; it is not validated, so delete it if the BAM "
        "has changed.",
    ),
]
OutputPCArg = Annotated[
    OutputPCOptions,
    typer.Option(
        help="Options for outputting path constraints in *.graph and *.cycles files."
    ),
]
PostProcessFlag = Annotated[
    bool,
    typer.Option(
        help="Postprocess the cycles/paths returned in greedy cycle extraction."
    ),
]
CycleDecompArg = Annotated[
    CycleDecompOptions,
    typer.Option(
        help="Cycle decomposition strategies, either directly perform greedy cycle extraction, "
        "or first try cycle minimization and if not feasible, switch to greedy."
    ),
]
IgnorePathConstraintsFlag = Annotated[
    bool,
    typer.Option(
        help="If specified, ignore path constraints in cycle decomposition."
    ),
]
SolverArg = Annotated[Solver, typer.Option(help="LP solver to use.")]
ThreadsArg = Annotated[
    int,
    typer.Option(
        help="Number of threads reserved for integer program solvers."
    ),
]
SolverTimeLimitArg = Annotated[
    int,
    typer.Option(
        help="Maximum running time (in seconds) reserved for integer program solvers."
    ),
]
GlobalTimeLimitArg = Annotated[
    int,
    typer.Option(
        help="Maximum running time (in seconds) reserved for full sample analysis."
    ),
]
AlphaArg = Annotated[
    float,
    typer.Option(
        help="Parameter used to balance CN weight and path constraints in greedy cycle extraction."
    ),
]
ReferenceGenomeArg = Annotated[
    core_types.ReferenceGenome,
    typer.Option(help="Reference genome."),
]
ExtraContigsArg = Annotated[
    Optional[pathlib.Path],
    typer.Option(
        help="Text file of additional contig names (one per line, first column) "
        "to include alongside standard chromosomes when reading chr sizes from "
        "the BAM header."
    ),
]
CentromereFileArg = Annotated[
    pathlib.Path,
    typer.Option(
        help="Centromere BED file (chr, start, end). See docs for format."
    ),
]


@coral_app.callback()
def show_version(
    version: Annotated[
        Optional[bool],
        typer.Option(
            "--version", "-v",
            callback = version_callback,
            is_eager = True,
            help = "Get the CoRAL version.",
        ),
    ] = None,
) -> None:
    pass


@coral_app.command(help="Filter and merge amplified intervals.")
def seed(
    ctx: typer.Context,
    cn_seg: CnSegArg,
    output_prefix: OutputPrefixArg,
    lr_bam: BamArg,
    centromere_file: CentromereFileArg,
    gain: Annotated[
        float,
        typer.Option(
            help="CN gain threshold for interval to be considered as a seed."
        ),
    ] = 6.0,
    min_seed_size: Annotated[
        float,
        typer.Option(
            help="Minimum size (in bp) for interval to be considered as a seed."
        ),
    ] = 100000,
    max_seg_gap: Annotated[
        float,
        typer.Option(
            help="Maximum gap size (in bp) to merge two proximal intervals."
        ),
    ] = 300000,
    extra_contigs: ExtraContigsArg = None,
) -> None:
    print(
        f"{colorama.Style.DIM}{colorama.Fore.LIGHTYELLOW_EX}"
        f"Performing seeding mode with options: {ctx.params}"
        f"{colorama.Style.RESET_ALL}"
    )
    if "/" in output_prefix:
        os.makedirs(os.path.dirname(output_prefix), exist_ok=True)
    chr_sizes = build_chr_sizes_from_bam(lr_bam, extra_contigs)
    run_seeding(
        cn_seg,
        output_prefix,
        gain,
        min_seed_size,
        max_seg_gap,
        centromere_file,
        chr_sizes,
    )


@coral_app.command(help="Reconstruct focal amplifications")
def reconstruct(
    ctx: typer.Context,
    output_prefix: OutputPrefixArg,
    lr_bam: BamArg,
    cnv_seed: CnvSeedArg,
    cn_seg: CnSegArg,
    global_time_limit: GlobalTimeLimitArg = 21600,  # 6 hrs in seconds
    cycle_decomp_mode: CycleDecompArg = CycleDecompOptions.MAX_WEIGHT,
    cycle_decomp_alpha: AlphaArg = 0.01,
    solver: SolverArg = Solver.GUROBI,
    solver_time_limit: SolverTimeLimitArg = 7200,  # 2 hrs in seconds
    solver_threads: ThreadsArg = -1,
    output_path_constraints: OutputPCArg = OutputPCOptions.LONGEST,
    postprocess_greedy_sol: PostProcessFlag = False,
    skip_cycle_decomp: Annotated[
        bool,
        typer.Option(
            help="If specified, only reconstruct and output the breakpoint graph for all amplicons.",
        ),
    ] = False,
    min_bp_support: Annotated[
        float,
        typer.Option(
            help="Ignore breakpoints with less than (min_bp_support * normal coverage) long read support."
        ),
    ] = 1.0,
    ignore_path_constraints: IgnorePathConstraintsFlag = False,
    profile: Annotated[
        bool, typer.Option(help="Profile resource usage.")
    ] = False,
    log_file: ReconstructLogArg = None,
    verbose: VerboseFlag = False,
    cache_reads: CacheReadsFlag = False,
) -> None:
    print(
        f"{colorama.Style.DIM}{colorama.Fore.LIGHTYELLOW_EX}"
        f"Performing reconstruction with options: {ctx.params}"
        f"{colorama.Style.RESET_ALL}"
    )

    solver_output_dir = pathlib.Path.cwd()
    solver_output_prefix = output_prefix
    if output_prefix.rfind("/") > 0:
        solver_output_dir = output_prefix[: output_prefix.rfind("/")]
        solver_output_prefix = output_prefix[output_prefix.rfind("/") + 1 :]
    pathlib.Path(f"{solver_output_dir}/models").mkdir(
        parents=True, exist_ok=True
    )
    # validate_cycle_flags(ctx)

    log_fn = pathlib.Path(f"{output_prefix}_reconstruct.log")
    if log_file:
        log_fn = log_file
    setup_logging(log_fn, verbose=verbose)
    if not skip_cycle_decomp:
        warn_if_not_using_gurobi(solver)
    logging.getLogger("pyomo").setLevel(logging.INFO)
    global_state.STATE_PROVIDER.should_profile = profile
    global_state.STATE_PROVIDER.output_prefix = output_prefix
    global_state.STATE_PROVIDER.time_limit_s = global_time_limit

    b2bn = infer_breakpoint_graph.reconstruct_graphs(
        lr_bam,
        cnv_seed,
        cn_seg,
        output_prefix,
        output_path_constraints,
        min_bp_support,
        cache_chimeric_alignments = cache_reads,
    )
    # Write the summary immediately after graph reconstruction, so that it
    # always exists downstream (AmpliconClassifier uses it as a marker that
    # reconstruction ran), including when no amplicons were found, when cycle
    # decomposition is skipped, or if decomposition is later interrupted.
    summary.output.output_summary_amplicon_stats(
        {bp_graph.amplicon_idx: None for bp_graph in b2bn.lr_graph},
        b2bn.lr_graph,
    )
    solver_options = datatypes.SolverOptions(
        num_threads=solver_threads,
        time_limit_s=solver_time_limit,
        output_dir=solver_output_dir,
        output_prefix=solver_output_prefix,
        model_prefix="pyomo",
        solver=solver,
    )
    if not skip_cycle_decomp:
        cycle_decomposition.reconstruct_cycles(
            b2bn.lr_graph,
            solver_options,
            cycle_decomp_mode,
            cycle_decomp_alpha,
            should_postprocess_greedy_sol=postprocess_greedy_sol,
            pc_output_option=output_path_constraints,
            ignore_path_constraints=ignore_path_constraints,
        )

    b2bn.closebam()
    if profile:
        summary.output.add_resource_usage_summary(solver_options)
    print("\nCompleted reconstruction.")


@coral_app.command(
    name="cycle", help="Pass existing breakpoint file directly to LP solver."
)
def cycle_decomposition_mode(
    ctx: typer.Context,
    bp_graph: Annotated[
        typer.FileText, typer.Option(help="Existing BP graph file.")
    ],
    output_prefix: OutputPrefixArg,
    alpha: AlphaArg = 0.01,
    solver_time_limit: SolverTimeLimitArg = 7200,
    threads: ThreadsArg = -1,
    solver: SolverArg = Solver.GUROBI,
    global_time_limit: GlobalTimeLimitArg = 21600,
    cycle_decomp_mode: CycleDecompArg = CycleDecompOptions.MAX_WEIGHT,
    output_path_constraints: OutputPCArg = OutputPCOptions.LONGEST,
    postprocess_greedy_sol: PostProcessFlag = False,
    ignore_path_constraints: IgnorePathConstraintsFlag = False,
    profile: Annotated[
        bool, typer.Option(help="Profile resource usage.")
    ] = False,
    log_file: ReconstructLogArg = None,
    verbose: VerboseFlag = False,
) -> None:
    print(
        f"{colorama.Style.DIM}{colorama.Fore.LIGHTYELLOW_EX}"
        f"Performing reconstruction with options: {ctx.params}"
        f"{colorama.Style.RESET_ALL}"
    )

    solver_output_dir = pathlib.Path.cwd()
    solver_output_prefix = output_prefix
    if output_prefix.rfind("/") > 0:
        solver_output_dir = pathlib.Path(
            output_prefix[: output_prefix.rfind("/")]
        )
        solver_output_prefix = output_prefix[output_prefix.rfind("/") + 1 :]
    pathlib.Path(f"{solver_output_dir}/models").mkdir(
        parents=True, exist_ok=True
    )

    log_fn = pathlib.Path(f"{output_prefix}_cycle_decomposition.log")
    if log_file:
        log_fn = log_file
    setup_logging(log_fn, verbose=verbose)
    warn_if_not_using_gurobi(solver)
    logging.getLogger("pyomo").setLevel(logging.ERROR)
    global_state.STATE_PROVIDER.should_profile = profile
    global_state.STATE_PROVIDER.output_prefix = output_prefix
    global_state.STATE_PROVIDER.time_limit_s = global_time_limit

    parsed_bp_graph = parse_breakpoint_graph(bp_graph)
    amplicon_idx = int(bp_graph.name.split("_")[-2].split("amplicon")[1])
    parsed_bp_graph.amplicon_idx = amplicon_idx - 1
    parsed_bp_graph.infer_amplicon_intervals(amplicon_idx - 1)

    solver_options = datatypes.SolverOptions(
        num_threads=threads,
        time_limit_s=solver_time_limit,
        output_dir=solver_output_dir,
        output_prefix=solver_output_prefix,
        model_prefix="pyomo",
        solver=solver,
    )
    if cycle_decomp_mode == datatypes.CycleDecompOptions.MAX_WEIGHT:
        cycle_decomposition.cycle_decomposition_single_graph(
            parsed_bp_graph,
            solver_options,
            alpha,
            should_postprocess=postprocess_greedy_sol,
            should_force_greedy=True,
            pc_output_option=output_path_constraints,
            ignore_path_constraints=ignore_path_constraints,
        )
    else:
        cycle_decomposition.cycle_decomposition_single_graph(
            parsed_bp_graph,
            solver_options,
            alpha,
            should_postprocess=postprocess_greedy_sol,
            should_force_greedy=False,
            pc_output_option=output_path_constraints,
            ignore_path_constraints=ignore_path_constraints,
        )
    if profile:
        summary.output.add_resource_usage_summary(solver_options)
    print("\nCompleted cycle reconstruction.")


@coral_app.command(
    name="cycle_all",
    help="Pass all breakpoint files in directory to LP solver.",
)
def cycle_decomposition_all_mode(
    ctx: typer.Context,
    bp_dir: Annotated[
        pathlib.Path,
        typer.Option(help="Directory containing breakpoint graph files."),
    ],
    output_prefix: OutputPrefixArg,
    alpha: AlphaArg = 0.01,
    solver_time_limit: SolverTimeLimitArg = 7200,
    threads: ThreadsArg = -1,
    solver: SolverArg = Solver.GUROBI,
    global_time_limit: GlobalTimeLimitArg = 21600,
    cycle_decomp_mode: CycleDecompArg = CycleDecompOptions.MAX_WEIGHT,
    output_path_constraints: OutputPCArg = OutputPCOptions.LONGEST,
    postprocess_greedy_sol: PostProcessFlag = False,
    profile: Annotated[
        bool, typer.Option(help="Profile resource usage.")
    ] = False,
    ignore_path_constraints: IgnorePathConstraintsFlag = False,
    log_file: ReconstructLogArg = None,
    verbose: VerboseFlag = False,
) -> None:
    print(
        f"{colorama.Style.DIM}{colorama.Fore.LIGHTYELLOW_EX}"
        f"Performing reconstruction with options: {ctx.params}"
        f"{colorama.Style.RESET_ALL}"
    )

    solver_output_dir = pathlib.Path.cwd()
    solver_output_prefix = output_prefix
    if output_prefix.rfind("/") > 0:
        solver_output_dir = output_prefix[: output_prefix.rfind("/")]
        solver_output_prefix = output_prefix[output_prefix.rfind("/") + 1 :]
    pathlib.Path(f"{solver_output_dir}/models").mkdir(
        parents=True, exist_ok=True
    )

    log_fn = pathlib.Path(f"{output_prefix}_cycle_decomposition.log")
    if log_file:
        log_fn = log_file
    setup_logging(log_fn, verbose=verbose)
    warn_if_not_using_gurobi(solver)
    logging.getLogger("pyomo").setLevel(logging.ERROR)
    logging.getLogger("gurobipy").setLevel(logging.ERROR)

    global_state.STATE_PROVIDER.should_profile = profile
    global_state.STATE_PROVIDER.output_prefix = output_prefix
    global_state.STATE_PROVIDER.time_limit_s = global_time_limit

    bp_graphs = get_all_graphs_from_dir(bp_dir)
    for graph in bp_graphs:
        graph.infer_amplicon_intervals(graph.amplicon_idx - 1)

    solver_options = datatypes.SolverOptions(
        num_threads=threads,
        time_limit_s=solver_time_limit,
        output_dir=solver_output_dir,
        output_prefix=solver_output_prefix,
        model_prefix="pyomo",
        solver=solver,
    )
    if cycle_decomp_mode == datatypes.CycleDecompOptions.MAX_WEIGHT:
        cycle_decomposition.cycle_decomposition_all_graphs(
            bp_graphs,
            solver_options,
            alpha,
            should_postprocess=postprocess_greedy_sol,
            should_force_greedy=True,
            pc_output_option=output_path_constraints,
            ignore_path_constraints=ignore_path_constraints,
        )
    else:
        cycle_decomposition.cycle_decomposition_all_graphs(
            bp_graphs,
            solver_options,
            alpha,
            should_postprocess=postprocess_greedy_sol,
            should_force_greedy=False,
            pc_output_option=output_path_constraints,
            ignore_path_constraints=ignore_path_constraints,
        )
    if profile:
        summary.output.add_resource_usage_summary(solver_options)
    print("\nCompleted cycle reconstruction.")


@coral_app.command(
    name="hsr",
    help="Detect possible integration points of ecDNA HSR amplifications.",
)
def hsr_mode(
    ctx: typer.Context,
    lr_bam: BamArg,
    cn_seg: CnSegArg,
    output_prefix: OutputPrefixArg,
    cycles: Annotated[
        typer.FileText,
        typer.Option(help="AmpliconSuite-formatted cycles file."),
    ],
    normal_cov: Annotated[
        float, typer.Option(help="Estimated diploid coverage.")
    ],
    bp_match_cutoff: Annotated[
        int, typer.Option(help="Breakpoint matching cutoff.")
    ] = 100,
    bp_match_cutoff_clustering: Annotated[
        int,
        typer.Option(help="Crude breakpoint matching cutoff for clustering."),
    ] = 2000,
    extra_contigs: ExtraContigsArg = None,
) -> None:
    print(
        f"{colorama.Style.DIM}{colorama.Fore.LIGHTYELLOW_EX}"
        f"Performing HSR mode with options: {ctx.params}"
        f"{colorama.Style.RESET_ALL}"
    )
    if lr_bam:
        global_state.STATE_PROVIDER.chr_sizes = build_chr_sizes_from_bam(
            lr_bam, extra_contigs
        )
    hsr.locate_hsrs(
        lr_bam,
        cycles,
        cn_seg,
        output_prefix,
        normal_cov,
        bp_match_cutoff,
        bp_match_cutoff_clustering,
    )


@coral_app.command(
    name="plot",
    help="Generate plots of amplicon cycles and/or graph from AA-formatted output files",
)
def plot_mode(
    ctx: typer.Context,
    ref: ReferenceGenomeArg,
    output_prefix: OutputPrefixArg,
    graph: Annotated[
        Optional[typer.FileText],
        typer.Option(help="AmpliconSuite-formatted graph file (*_graph.txt)."),
    ] = None,
    bam: BamArg = None,
    cycles: Annotated[
        Optional[typer.FileText],
        typer.Option(
            help="AmpliconSuite-formatted cycles file (*_cycles.txt)."
        ),
    ] = None,
    num_cycles: Annotated[
        Optional[int],
        typer.Option(help="Only plot the first NUM_CYCLES cycles."),
    ] = None,
    region: Annotated[
        Optional[str],
        typer.Option(
            help="Specifically visualize only this region, argument formatted as 'chr1:pos1-pos2'."
        ),
    ] = None,
    only_cyclic_paths: Annotated[
        bool, typer.Option(help="Only plot cyclic paths from cycles file.")
    ] = False,
    max_coverage: Annotated[
        float,
        typer.Option(
            help="Limit the maximum visualized coverage in the graph."
        ),
    ] = float("inf"),
    min_mapq: Annotated[
        float,
        typer.Option(
            help="Minimum mapping quality to count read in coverage plotting."
        ),
    ] = 0.0,
    gene_subset_list: Annotated[
        list[str],
        typer.Option(
            help="List of genes to visualize (will show all by default)."
        ),
    ] = [],
    gene_subset_file: Annotated[
        Optional[pathlib.Path],
        typer.Option(
            help="Text or CSV file containing gene names to visualize "
            "(will show all by default)."
        ),
    ] = None,
    hide_genes: Annotated[
        bool, typer.Option(help="Do not show gene track.")
    ] = False,
    gene_fontsize: Annotated[
        float,
        typer.Option(
            help="Change size of gene font unless --font-size is explicitly "
            "supplied."
        ),
    ] = 12.0,
    font_size: Annotated[
        float,
        typer.Option(
            min=0,
            callback=validate_font_size_multiplier,
            help="Multiplier for all plot text and axis styling; 0 hides text "
            "and axis ticks. When explicitly supplied, overrides "
            "--gene-fontsize.",
        ),
    ] = 1.0,
    width: Annotated[
        Optional[float],
        typer.Option(
            min=0.01,
            help="Final plot width in inches (default: 12).",
        ),
    ] = None,
    aspect_ratio: Annotated[
        Optional[float],
        typer.Option(
            min=0.01,
            help="Plot height divided by width; omit for content-aware height.",
        ),
    ] = None,
    offset: Annotated[
        float,
        typer.Option(
            min=0,
            max=0.95,
            help="Fraction of horizontal space reserved for interval gaps.",
        ),
    ] = plot_amplicons.DEFAULT_INTERVAL_OFFSET,
    min_coord_width: Annotated[
        float,
        typer.Option(
            min=0,
            max=1,
            help="Minimum genomic-span fraction required to label both coordinates.",
        ),
    ] = plot_amplicons.DEFAULT_MIN_COORD_WIDTH,
    coverage_scale: Annotated[
        Literal["robust", "full"],
        typer.Option(
            help="Use robust outlier-resistant or full-range coverage scaling."
        ),
    ] = "robust",
    cycle_list: Annotated[
        Optional[str],
        typer.Option(help="Comma-separated path/cycle IDs, e.g. p1,c2."),
    ] = None,
    cycle_color_file: Annotated[
        Optional[pathlib.Path],
        typer.Option(
            exists=True,
            dir_okay=False,
            help="Deprecated and ignored; colors are fixed by path/cycle type.",
        ),
    ] = None,
    combined: Annotated[
        bool,
        typer.Option(
            help="Also stack graph and cycle panels into one combined figure."
        ),
    ] = False,
    dpi: Annotated[
        int,
        typer.Option(min=1, help="PNG resolution in dots per inch."),
    ] = 300,
    bushman_genes: Annotated[
        bool,
        typer.Option(
            help="Reduce gene set to the Bushman cancer-related gene set."
        ),
    ] = False,
    refgene_file: Annotated[
        Optional[pathlib.Path],
        typer.Option(
            help="Custom refGene-format file for the gene track. "
            "If provided, overrides the bundled gene file for the selected "
            "reference genome. Required when --ref other. "
            "See coral/supplemental_data/refGene_hg38.txt for the expected format."
        ),
    ] = None,
) -> None:
    print(
        f"{colorama.Style.DIM}{colorama.Fore.LIGHTYELLOW_EX}"
        f"Performing plot mode with options: {ctx.params}"
        f"{colorama.Style.RESET_ALL}"
    )
    if "/" in output_prefix:
        os.makedirs(os.path.dirname(output_prefix), exist_ok=True)

    plot_graph = False
    plot_cycles = False
    if graph:
        plot_graph = True
    if cycles:
        plot_cycles = True
    if not graph and not cycles:
        raise typer.BadParameter("Must input graph or cycles file to plot.")
    if combined and not (graph and cycles):
        raise typer.BadParameter(
            "--combined requires both --graph and --cycles."
        )
    effective_gene_fontsize = resolve_gene_fontsize(ctx, gene_fontsize)
    warn_if_genes_may_be_sampled(
        ref,
        refgene_file,
        gene_subset_list,
        gene_subset_file,
        hide_genes=hide_genes,
        bushman_genes=bushman_genes,
    )
    run_plot_amplicon(
        ref,
        bam,
        graph,
        cycles,
        output_prefix,
        num_cycles,
        max_coverage,
        min_mapq,
        gene_subset_list,
        effective_gene_fontsize,
        region,
        should_plot_graph=plot_graph,
        should_plot_cycles=plot_cycles,
        should_hide_genes=hide_genes,
        should_restrict_to_bushman_genes=bushman_genes,
        should_plot_only_cyclic_walks=only_cyclic_paths,
        font_size_multiplier=font_size,
        refgene_file=refgene_file,
        gene_subset_file=gene_subset_file,
        plot_width=width,
        aspect_ratio=aspect_ratio,
        interval_offset=offset,
        min_coord_width=min_coord_width,
        coverage_scale=coverage_scale,
        cycle_list=cycle_list,
        cycle_color_file=cycle_color_file,
        combine_graph_cycles=combined,
        dpi=dpi,
    )


@coral_app.command(
    name="plot_all",
    help="Generate plots for all amplicons in a given directory.",
)
def plot_all_mode(
    ctx: typer.Context,
    ref: ReferenceGenomeArg,
    output_prefix: OutputPrefixArg,
    reconstruction_dir: Annotated[
        Optional[pathlib.Path],
        typer.Option(help="Reconstruction directory."),
    ] = None,
    cycles_dir: Annotated[
        Optional[pathlib.Path],
        typer.Option(help="Cycle directory."),
    ] = None,
    graph_dir: Annotated[
        Optional[pathlib.Path],
        typer.Option(help="Graph directory."),
    ] = None,
    bam: BamArg = None,
    only_cyclic_paths: Annotated[
        bool, typer.Option(help="Only plot cyclic paths from cycles file.")
    ] = False,
    num_cycles: Annotated[
        Optional[int],
        typer.Option(help="Only plot the first NUM_CYCLES cycles."),
    ] = None,
    max_coverage: Annotated[
        float,
        typer.Option(
            help="Limit the maximum visualized coverage in the graph."
        ),
    ] = float("inf"),
    min_mapq: Annotated[
        float,
        typer.Option(
            help="Minimum mapping quality to count read in coverage plotting."
        ),
    ] = 0.0,
    region: Annotated[
        Optional[str],
        typer.Option(
            help="Specifically visualize only this region, argument formatted as 'chr1:pos1-pos2'."
        ),
    ] = None,
    gene_subset_list: Annotated[
        list[str],
        typer.Option(
            help="List of genes to visualize (will show all by default)."
        ),
    ] = [],
    gene_subset_file: Annotated[
        Optional[pathlib.Path],
        typer.Option(
            help="Text or CSV file containing gene names to visualize "
            "(will show all by default)."
        ),
    ] = None,
    hide_genes: Annotated[
        bool, typer.Option(help="Do not show gene track.")
    ] = False,
    gene_fontsize: Annotated[
        float,
        typer.Option(
            help="Change size of gene font unless --font-size is explicitly "
            "supplied."
        ),
    ] = 12.0,
    font_size: Annotated[
        float,
        typer.Option(
            min=0,
            callback=validate_font_size_multiplier,
            help="Multiplier for all plot text and axis styling; 0 hides text "
            "and axis ticks. When explicitly supplied, overrides "
            "--gene-fontsize.",
        ),
    ] = 1.0,
    width: Annotated[
        Optional[float],
        typer.Option(
            min=0.01, help="Final plot width in inches (default: 12)."
        ),
    ] = None,
    aspect_ratio: Annotated[
        Optional[float],
        typer.Option(
            min=0.01,
            help="Plot height divided by width; omit for content-aware height.",
        ),
    ] = None,
    offset: Annotated[
        float,
        typer.Option(
            min=0,
            max=0.95,
            help="Fraction of horizontal space reserved for interval gaps.",
        ),
    ] = plot_amplicons.DEFAULT_INTERVAL_OFFSET,
    min_coord_width: Annotated[
        float,
        typer.Option(
            min=0,
            max=1,
            help="Minimum genomic-span fraction required to label both coordinates.",
        ),
    ] = plot_amplicons.DEFAULT_MIN_COORD_WIDTH,
    coverage_scale: Annotated[
        Literal["robust", "full"],
        typer.Option(
            help="Use robust outlier-resistant or full-range coverage scaling."
        ),
    ] = "robust",
    cycle_list: Annotated[
        Optional[str],
        typer.Option(help="Comma-separated path/cycle IDs, e.g. p1,c2."),
    ] = None,
    cycle_color_file: Annotated[
        Optional[pathlib.Path],
        typer.Option(
            exists=True,
            dir_okay=False,
            help="Deprecated and ignored; colors are fixed by path/cycle type.",
        ),
    ] = None,
    combined: Annotated[
        bool,
        typer.Option(
            help="Also stack graph and cycle panels into one combined figure."
        ),
    ] = False,
    dpi: Annotated[
        int,
        typer.Option(min=1, help="PNG resolution in dots per inch."),
    ] = 300,
    bushman_genes: Annotated[
        bool,
        typer.Option(
            help="Reduce gene set to the Bushman cancer-related gene set."
        ),
    ] = False,
    profile: Annotated[
        bool, typer.Option(help="Profile resource usage.")
    ] = False,
    refgene_file: Annotated[
        Optional[pathlib.Path],
        typer.Option(
            help="Custom refGene-format file for the gene track. "
            "If provided, overrides the bundled gene file for the selected "
            "reference genome. Required when --ref other. "
            "See coral/supplemental_data/refGene_hg38.txt for the expected format."
        ),
    ] = None,
) -> None:
    print(
        f"{colorama.Style.DIM}{colorama.Fore.LIGHTYELLOW_EX}"
        f"Performing plot_all mode with options: {ctx.params}"
        f"{colorama.Style.RESET_ALL}"
    )
    if "/" in output_prefix:
        pathlib.Path(output_prefix).mkdir(parents=True, exist_ok=True)
    global_state.STATE_PROVIDER.should_profile = profile
    effective_gene_fontsize = resolve_gene_fontsize(ctx, gene_fontsize)

    # TODO: make this into a typer validation function, re-use in score mode
    shared_dir_set = reconstruction_dir is not None
    separate_dirs_set = (cycles_dir is not None) or (graph_dir is not None)
    if shared_dir_set == separate_dirs_set:
        raise typer.BadParameter(
            "Must specify either a shared reconstruction directory or "
            "separate graph or cycles directories."
        )
    if combined and not shared_dir_set:
        raise typer.BadParameter(
            "--combined requires --reconstruction-dir so graph and cycle "
            "files can be paired."
        )

    warn_if_genes_may_be_sampled(
        ref,
        refgene_file,
        gene_subset_list,
        gene_subset_file,
        hide_genes=hide_genes,
        bushman_genes=bushman_genes,
    )

    if shared_dir_set:
        reconstruction_paths = get_reconstruction_paths_from_shared_dir(
            reconstruction_dir  # type: ignore[arg-type]
        )
        if not reconstruction_paths:
            raise typer.BadParameter(
                f"No reconstruction files found in the given directory: {reconstruction_dir}"
            )
        for graph_path, cycle_path in reconstruction_paths:
            with graph_path.open("r") as graph_file:
                cycle_file = (
                    None if cycle_path is None else cycle_path.open("r")
                )
                amplicon_idx = int(
                    graph_path.name.split("_")[-2].split("amplicon")[1]
                )
                run_plot_amplicon(
                    ref,
                    bam,
                    graph_file,
                    cycle_file,
                    output_prefix=f"{output_prefix}_amplicon{amplicon_idx}",
                    num_cycles=num_cycles,
                    max_coverage=max_coverage,
                    min_mapq=min_mapq,
                    gene_subset_list=gene_subset_list,
                    gene_fontsize=effective_gene_fontsize,
                    font_size_multiplier=font_size,
                    region=region,
                    should_plot_graph=True,
                    should_plot_cycles=True
                    if cycle_file is not None
                    else False,
                    should_hide_genes=hide_genes,
                    should_restrict_to_bushman_genes=bushman_genes,
                    should_plot_only_cyclic_walks=only_cyclic_paths,
                    refgene_file=refgene_file,
                    gene_subset_file=gene_subset_file,
                    legend_output_prefix=output_prefix,
                    plot_width=width,
                    aspect_ratio=aspect_ratio,
                    interval_offset=offset,
                    min_coord_width=min_coord_width,
                    coverage_scale=coverage_scale,
                    cycle_list=cycle_list,
                    cycle_color_file=cycle_color_file,
                    combine_graph_cycles=combined,
                    dpi=dpi,
                )
                if cycle_file is not None:
                    cycle_file.close()
    else:
        if graph_dir is not None:
            for graph_path in graph_dir.glob("*_graph.txt"):
                with graph_path.open("r") as graph_file:
                    amplicon_idx = int(
                        graph_path.name.split("_")[-2].split("amplicon")[1]
                    )
                    run_plot_amplicon(
                        ref,
                        bam,
                        graph_file,
                        None,
                        output_prefix=f"{output_prefix}_amplicon{amplicon_idx}",
                        num_cycles=num_cycles,
                        max_coverage=max_coverage,
                        min_mapq=min_mapq,
                        gene_subset_list=gene_subset_list,
                        gene_fontsize=effective_gene_fontsize,
                        font_size_multiplier=font_size,
                        region=region,
                        should_plot_graph=True,
                        should_plot_cycles=False,
                        should_hide_genes=hide_genes,
                        should_restrict_to_bushman_genes=bushman_genes,
                        should_plot_only_cyclic_walks=only_cyclic_paths,
                        refgene_file=refgene_file,
                        gene_subset_file=gene_subset_file,
                        legend_output_prefix=output_prefix,
                        plot_width=width,
                        aspect_ratio=aspect_ratio,
                        interval_offset=offset,
                        min_coord_width=min_coord_width,
                        coverage_scale=coverage_scale,
                        cycle_list=cycle_list,
                        cycle_color_file=cycle_color_file,
                        combine_graph_cycles=combined,
                        dpi=dpi,
                    )
        if cycles_dir is not None:
            for cycles_path in cycles_dir.glob("*_cycles.txt"):
                with cycles_path.open("r") as cycle_file:
                    amplicon_idx = int(
                        cycles_path.name.split("_")[-2].split("amplicon")[1]
                    )
                    run_plot_amplicon(
                        ref,
                        bam,
                        None,
                        cycle_file,
                        output_prefix=f"{output_prefix}_amplicon{amplicon_idx}",
                        num_cycles=num_cycles,
                        max_coverage=max_coverage,
                        min_mapq=min_mapq,
                        gene_subset_list=gene_subset_list,
                        gene_fontsize=effective_gene_fontsize,
                        font_size_multiplier=font_size,
                        region=region,
                        should_plot_graph=False,
                        should_plot_cycles=True,
                        should_hide_genes=hide_genes,
                        should_restrict_to_bushman_genes=bushman_genes,
                        should_plot_only_cyclic_walks=only_cyclic_paths,
                        refgene_file=refgene_file,
                        gene_subset_file=gene_subset_file,
                        plot_width=width,
                        aspect_ratio=aspect_ratio,
                        interval_offset=offset,
                        min_coord_width=min_coord_width,
                        coverage_scale=coverage_scale,
                        cycle_list=cycle_list,
                        cycle_color_file=cycle_color_file,
                        combine_graph_cycles=combined,
                        dpi=dpi,
                    )


@coral_app.command(
    name="cycle2bed", help="Convert cycle files in AA format to bed format."
)
def cycle2bed_mode(
    ctx: typer.Context,
    cycle_file: Annotated[
        typer.FileText,
        typer.Option(
            help="AmpliconSuite-formatted cycles file (*_cycles.txt)."
        ),
    ],
    output_file: Annotated[str, typer.Option(help="Output file name.")],
    num_cycles: Annotated[
        Optional[int],
        typer.Option(help="Only plot the first NUM_CYCLES cycles."),
    ] = None,
    rotate_to_min: Annotated[
        bool,
        typer.Option(
            help="Output cycles starting from the canonically smallest segment with positive strand."
        ),
    ] = False,
) -> None:
    print(
        f"{colorama.Style.DIM}{colorama.Fore.LIGHTYELLOW_EX}"
        f"Performing cycle to bed mode with options: {ctx.params}"
        f"{colorama.Style.RESET_ALL}"
    )
    cycle2bed.convert_cycles_to_bed(
        cycle_file, output_file, rotate_to_min, num_cycles, print_command=True
    )


@coral_app.command(
    name="plot_cn",
    help="Generate CN plots from .cnr (Copy Number Ratio) files generated by CNVkit.",
)
def plot_cn_mode(
    ctx: typer.Context,
    cnr: Annotated[
        typer.FileText,
        typer.Option(help="CNVkit-generated .cnr (Copy Number Ratio) file."),
    ],
    output_prefix: OutputPrefixArg,
    name: Annotated[str, typer.Option(help="Name of sample.")],
) -> None:
    print(
        f"{colorama.Style.DIM}{colorama.Fore.LIGHTYELLOW_EX}"
        f"Performing plot mode with options: {ctx.params}"
        f"{colorama.Style.RESET_ALL}"
    )
    plot_cn.plot_cnr(cnr, output_prefix, name)


@coral_app.command(
    name="score", help="Score cycle reconstructions vs. ground-truth."
)
def score_mode(
    ctx: typer.Context,
    ground_truth: Annotated[
        pathlib.Path, typer.Option(help="Ground-truth directory.")
    ],
    output_prefix: OutputPrefixArg,
    reconstruction_dir: Annotated[
        pathlib.Path, typer.Option(help="Reconstruction directory.")
    ],
    cycles_dir: Annotated[
        Optional[pathlib.Path],
        typer.Option(help="Cycle directory."),
    ] = None,
    tolerance: Annotated[
        int, typer.Option(help="Breakpoint matching tolerance.")
    ] = 100,
    to_skip: Annotated[
        Optional[list[str]], typer.Option(help="List of datasets to skip.")
    ] = None,
) -> None:
    print(
        f"{colorama.Style.DIM}{colorama.Fore.LIGHTYELLOW_EX}"
        f"Performing score mode with options: {ctx.params}"
        f"{colorama.Style.RESET_ALL}"
    )
    pathlib.Path(f"{output_prefix}").mkdir(parents=True, exist_ok=True)

    logging.basicConfig(
        filename=f"{output_prefix}/score_reconstruction.log",
        filemode="w+",
        level=logging.DEBUG,
        format="%(asctime)s:%(levelname)-4s [%(filename)s:%(lineno)d] %(message)s",
    )
    logger.info(f"CoRAL version {get_coral_version()}")
    score_simulation.score_simulations(
        ground_truth,
        reconstruction_dir=reconstruction_dir,
        cycles_dir=cycles_dir,  # type: ignore[arg-type]
        output_prefix=output_prefix,
        tolerance=tolerance,
        to_skip=to_skip if to_skip else [],
    )


@coral_app.command(
    name="plot_resources",
    help="Generate plots of resource usage.",
)
def plot_resource_usage(
    ctx: typer.Context,
    reconstruction_dir: Annotated[
        pathlib.Path, typer.Option(help="Reconstruction directory.")
    ],
    output_prefix: OutputPrefixArg,
) -> None:
    print(
        f"{colorama.Style.DIM}{colorama.Fore.LIGHTYELLOW_EX}"
        f"Performing plot resource usage mode with options: {ctx.params}"
        f"{colorama.Style.RESET_ALL}"
    )
    pathlib.Path(f"{output_prefix}").mkdir(parents=True, exist_ok=True)

    summary.parsing.plot_resource_usage(reconstruction_dir, output_prefix)
