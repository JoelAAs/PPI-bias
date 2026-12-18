configfile: "config_files/config_uniport_pod.yaml"
import pandas as pd
from collections import defaultdict
from scipy.stats import fisher_exact, false_discovery_control
from src.Analysis.aggregate_support import aggregate_inferred_experiments
from src.support_functions import read_fasta

#### Config

datasets = config["datasets"]
prediction_models = ["AF", "RF2-PPI", "DCA"]
network_types = ["directional", "undirectional"]
#expected_output += colocalisation_plot + go_jaccards_plot + hydro_delta_plot +  do_jaccards_plot
#expected_output += negatome_compare + matched_colocalisation_plot + negatome_entropy


## Sub workflows
include: "src/FormatFiltering/FormatingFiltering.smk"

include: "src/ExperimentalSearchSpace/experimental_search_space.smk"
include: "src/ExperimentalSearchSpace/CountProteinPairs.smk"

include: "src/Analysis/CellLine/cell_line_analysis.smk"
include: "src/Analysis/CellLine/GetCellLineAnnotation.smk"
include: "src/Analysis/DetectionMethod/detection_method.smk"
include: "src/Analysis/ExperimentalNegatome/experimental_negatome.smk"
include: "src/Analysis/ExternalFDR/ExternalFDR.smk"
include: "src/Analysis/AbundanceAwareDetection/MCMC_abundance.smk"

include: "src/Analysis/Annotation/AnnotationProbabilities.smk"
include: "src/Analysis/Annotation/InterfaceStatistics.smk"
include: "src/Analysis/InterfaceStatistics/ProteinInterfaces.smk"

include: "src/Analysis/Expression/Coexpression.smk"
include: "src/Analysis/Co-essentiality/CoEssensiality.smk"
include: "src/Analysis/MethodConcordance/MethodConcordance.smk"
include: "src/Analysis/ProteinPromiscuity/ProteinPromiscuity.smk"
include: "src/Analysis/ProteinPromiscuity/AutoActivatorsContaminants.smk"

include: "src/Analysis/NegatomeComparison/NegatomeAnalysis.smk"
include: "src/Analysis/NegatomeComparison/CompareSharedBaits.smk"
include: "src/Analysis/CheckAgainstPredictions/CheckAgainstPredicted.smk"
include: "src/Analysis/CheckAgainstPredictions/CheckAgainstOtherMethods.smk"

include: "src/PPIClassification/Embeddings/Embeddings.smk"
include: "src/PPIClassification/DataSplit/GetGraphs.smk"
include: "src/PPIClassification/DataSplit/GenePartitions.smk"
include: "src/PPIClassification/DataSplit/GenerateSplits.smk"
include: "src/PPIClassification/DataSplit/NaiveSplit.smk"
include: "src/PPIClassification/DataSplit/CheckRedundancy.smk"
include: "src/PPIClassification/ModelEvaluation/Evaluations.smk"
include: "src/PPIClassification/DatasetBalance/DatasetBalance.smk"


include: "src/PPIClassification/Classification/Classifiers.smk"
include: "src/PPIClassification/Classification/EvaluatePredefinedSplits.smk"
include: "src/PPIClassification/Report/Reporting.smk"
include: "src/Plotting/get_plots.smk"

wildcard_constraints:
    cell_line="_[_a-zA-Z]+",
    subset="[a-zA-Z0-9-]+",
    model="[_a-zA-Z0-9-]+",
    data="[_a-zA-Z0-9-]+",
    dataset="[_a-zA-Z0-9-]+",
    pid="[:a-zA-Z0-9-]+",
    neg_limit="[0-9.]+",
    pos_limit="([0-9.]+|all)",
    model_configuration="[a-z0-9]+",
    selected_data="[a-z0-9_.]+",
    network_type="(directional|undirectional)",
    random="(-random)?",
    esm_model="[A-Za-z0-9]+",
    permutation="[0-9]+",
    classifier="[a-z]+",
    pair_set="(all|correct)",
    source="[a-zA-Z0-9]+",
    pos_set="(hippie|fdr|pod)",
    neg_set="(fdr|pod)",
    no="(-no)?",
    test_no="(-no)?",
    seed="[0-9]+",
    edge_type="(pos|neg)",
    exp_set="(fdr|pod)",
    set="seed_[0-9]+_(train|test)",
    state="(cand|nonobs)",
    test_state="(cand|nonobs)"

rule all:
    input:
        # Define sets for ILP input:
        expand("work_folder/naive_split/matched_for_ppi-split/pos/{pos_set}_{neg_set}.csv",
            pos_set=["hippie", "fdr", "pod"],
            neg_set=["fdr", "pod"]),

        # ML redef predef vs naive
        "work_folder/classification/performance/plot/predef_and_naive.svg",

        # ML embedding vs xgboost
        expand(
            "work_folder/classification/naive_split/plots/{network_type}_{classifier}_embedding_auc.svg",
             network_type="undirectional", classifier="xgboost"
        ),
        # Coessence
        expand("work_folder/analysis/coessentiality/plots/{network_type}_coessentiality_OR.svg", network_type=network_types),

        # Coexp
        expand("work_folder/analysis/coexpression/plots/{network_type}_expression_or_barplot.svg", network_type=network_types),

        # Shared annotation
        expand("work_folder/analysis/shared_annotation_proportions/plots/{network_type}_OR.svg", network_type=network_types),

        # Benchmarking
        "work_folder/analysis/other_methods/leave_out/fdr_for.csv",
        "work_folder/analysis/other_methods/precision/plots/precision.svg",
        "work_folder/analysis/predicted_interactions/precision/plot/pod_fdr.svg",
        "work_folder/analysis/predicted_interactions/spike/pod_domain_enrichment.tsv",
        "work_folder/analysis/predicted_interactions/spike/fdr_domain_enrichment.tsv",

        # Protein promiscuity
        expand("work_folder/analysis/ProteinPromiscuity/autoactivators/plot/{dataset}_feature_tests.svg",
            dataset=["ms", "y2h"]),
        expand("work_folder/analysis/ProteinPromiscuity/autoactivators/plot/{dataset}_pdist.svg",
            dataset=["ms", "y2h"]),
        expand("work_folder/analysis/ProteinPromiscuity/autoactivators/plot/{source}_feature_degree_tests.svg",
            source=["fdr", "pod"]),


        # Degree comparison
        expand("work_folder/analysis/ProteinPromiscuity/detection_distribution/plots/{dataset}_detectability_plot.svg",
            dataset=["ms", "y2h"]),
        expand("work_folder/analysis/ProteinPromiscuity/detection_distribution/plots/single/{dataset}.svg",
            dataset=["y2h", "ms"]), #Supplement examples fits


        "work_folder/analysis/ProteinPromiscuity/detection_distribution/plots/directional_ms_pod_degree_plot.svg",
        "work_folder/analysis/ProteinPromiscuity/detection_distribution/plots/directional_y2h_pod_degree_plot.svg",


        "work_folder/analysis/ProteinPromiscuity/detection_distribution/plots/directional_flat_pod_degree_plot.svg",
        "work_folder/analysis/ProteinPromiscuity/detection_distribution/plots/directional_ms_fdr_degree_plot.svg",
        
        expand(
            "work_folder/analysis/ProteinPromiscuity/detection_distribution/plots/single/{dataset}_pod.svg",
            dataset=["flat", "ms", "y2h"]
            ),
        "work_folder/analysis/ProteinPromiscuity/detection_distribution/plots/single/ms_fdr.svg",

        # Supplementary_plots
        ## Detectiions vs tests
        "work_folder/plots/POD/undirectional/flat_detections_vs_tests.svg",

        ## Top 5 detections vs tests
        "work_folder/analysis/FDR_aware/plots/detection_vs_tests_reference.svg",
        
        ## Bait/Prey saturation
        "work_folder/analysis/FDR_aware/plots/bait_vs_prey.svg",
        "work_folder/analysis/FDR_aware/plots/bait_vs_prey_searchspace.svg",
