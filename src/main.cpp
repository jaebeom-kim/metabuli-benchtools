#include "Parameters.h"

#include <iostream>
#include <string>
#include <vector>

// Tool entry points (defined in src/tools/*.cpp).
int grade(const Parameters &par);
int split(const Parameters &par);
int sampleQueries(const Parameters &par);
int gradeComposition(const Parameters &par);
int gradeClassification(const Parameters &par);
int taxidReport(const Parameters &par);
int gradePerTaxon(const Parameters &par);

namespace {

struct Tool {
    std::string name;
    int minPositionals;
    std::string usage;
    int (*run)(const Parameters &);
};

const std::vector<Tool> TOOLS = {
    {"grade", 3,
     "grade <classificationList> <mappingList> <taxonomyDir> [options]\n"
     "    Score classification results against answer sheets.\n"
     "    <classificationList>  file listing one classification-result path per line\n"
     "    <mappingList>         file listing one accession->taxid answer-sheet path per line (aligned to the above)\n"
     "    <taxonomyDir>         directory with names.dmp, nodes.dmp, merged.dmp\n"
     "  Options:\n"
     "    --test-type STR       gtdb | gtdb-amgsim | cami | cami-long | cami-euk | hiv | hiv-ex | over | kapk (default: gtdb)\n"
     "    --rank STR            comma-separated ranks to score (default: class,order,family,genus,species)\n"
     "    --read-id-col INT     0-based column holding the read id (default: 1)\n"
     "    --tax-id-col INT      0-based column holding the taxon id (default: 2)\n"
     "    --score-col INT       0-based column holding the score (default: 0)\n"
     "    --score-summary       also report avg score of TP and FP taxa per rank\n"
     "    --score-hist          write per-file per-rank TP/FP per-taxon score histograms (.scorehist.tsv)\n"
     "    --score-bins INT      histogram bins over [0,1] (default: 20)\n"
     "    --print-cols STR      comma-separated column indices to dump into .tp/.fp/.fn files\n"
     "    --opal                write OPAL-style profiling metrics per file (.opal.tsv):\n"
     "                          purity/completeness/F1/Jaccard on taxa presence, L1 norm,\n"
     "                          Bray-Curtis, Shannon, weighted/unweighted UniFrac (CAMI)\n"
     "    --amber               write AMBER-style taxonomic binning metrics per file\n"
     "                          (.amber.tsv, .amber_bins.tsv): per-bin purity/completeness\n"
     "                          averages, sample-weighted versions, accuracy, (A)RI, UniFrac\n"
     "    --skip-secondary      count only the first classification per read (GTDB only)\n"
     "    --verbosity INT       3 prints per-read decisions (default: 2)\n"
     "    --threads INT         number of OpenMP threads (default: 1)",
     grade},

    {"split", 4,
     "split <assemblyList> <taxonomyDir> <acc2taxid> <outputPrefix> [options]\n"
     "    Build exclusion + inclusion benchmark sets from an assembly list.\n"
     "    Emits the family/genus/species/subspecies exclusion sets, the database\n"
     "    assembly list, and the species/subspecies inclusion query pairs.\n"
     "    <assemblyList>        file listing one assembly accession per line\n"
     "    <taxonomyDir>         directory with names.dmp, nodes.dmp, merged.dmp\n"
     "    <acc2taxid>           assembly accession -> taxid mapping file\n"
     "    <outputPrefix>        output file prefix\n"
     "  Options:\n"
     "    --seed INT            random seed (default: 0)\n"
     "    --skip-validation     skip the exclusion/inclusion validation checks\n"
     "  Outputs: <outputPrefix>.database, <outputPrefix>.query.tsv, <outputPrefix>.summary",
     split},

    {"sample-queries", 2,
     "sample-queries <queryTsv> <outPrefix> [options]\n"
     "    Sample a diversity-maximizing subset of query genomes from a\n"
     "    split .query.tsv manifest (round-robin over SubjectTaxID).\n"
     "    <queryTsv>            the .query.tsv manifest from split\n"
     "    <outPrefix>           output prefix (required)\n"
     "  Options:\n"
     "    --number INT          total sample size across categories (required)\n"
     "    --ratio a,b,c,d,e,f   6 category weights: familyExcl,genusExcl,speciesExcl,\n"
     "                          subspeciesExcl,speciesIncl,subspeciesIncl (default: all 1);\n"
     "                          the inclusion weights count pairs (both members kept)\n"
     "    --seed INT            random seed (default: 0)\n"
     "  Outputs: <outPrefix>.query.tsv, <outPrefix>.summary",
     sampleQueries},

    {"grade-composition", 4,
     "grade-composition <profileList> <truthAbundance> <queryTsv> <taxonomyDir> [options]\n"
     "    Evaluate abundance/profiling estimates against MGSIM ground-truth abundances,\n"
     "    scoring each genome only as deep as its ExpectedRank (the ideal profile).\n"
     "    Per (group, rank) reports mean and SD across communities of L1, Bray-Curtis,\n"
     "    Purity, and Completeness.\n"
     "    <profileList>         5-column TSV: group(tool)  community  report  taxidCol  countCol\n"
     "                          (taxidCol/countCol are 1-based; countCol is per-taxon reads,\n"
     "                           e.g. Metabuli taxID=6, taxon_count=3; community keys into\n"
     "                           <truthAbundance>'s Community column)\n"
     "    <truthAbundance>      MGSIM communities *_abund.txt (cell) or *_wAbund.txt (sequence)\n"
     "    <queryTsv>            split/sample-queries .query.tsv (Accession -> QueryTaxID, ExpectedRank)\n"
     "    <taxonomyDir>         directory with names.dmp, nodes.dmp, merged.dmp\n"
     "  Options:\n"
     "    --rank STR            comma-separated ranks (default: species,genus)\n"
     "    --min-abundance F     detection threshold as a fraction (default: 0)\n"
     "    --filter P            drop smallest predicted taxa summing to P% per rank (CAMI-style; default: 0)",
     gradeComposition},

    {"taxid-report", 2,
     "taxid-report <taxidList> <taxonomyDir> [outReport]\n"
     "    Turn a list of taxonomy IDs into a Kraken/Metabuli-style hierarchical\n"
     "    report. Each input line counts as one read at its taxon; counts are\n"
     "    rolled up the taxonomy and printed as an indented tree.\n"
     "    <taxidList>           file with one taxid per line (first token of each\n"
     "                          line; blank/'#' lines skipped; 0 = unclassified)\n"
     "    <taxonomyDir>         directory with names.dmp, nodes.dmp, merged.dmp\n"
     "    [outReport]           output path (default: stdout)\n"
     "  Output columns: clade_proportion  clade_count  taxon_count  rank  taxID  name",
     taxidReport},

    {"grade-per-taxon", 3,
     "grade-per-taxon <classification.tsv> <mapping> <taxonomyDir> [options]\n"
     "    Per-true-taxon precision/recall of one classification result.\n"
     "    At each requested rank, every read is resolved to its true and predicted\n"
     "    taxon; each TRUE taxon gets recall = TP/truth_reads, precision =\n"
     "    TP/predicted_reads, and an FN breakdown (misassigned vs unassigned).\n"
     "    Taxa NOT in the ground truth are listed with the number of reads that\n"
     "    leaked into them (FP inflow).\n"
     "    <classification.tsv>  a single classification result (e.g. _classifications.tsv)\n"
     "    <mapping>             per-read answer sheet: accession<TAB>taxid (or CAMI format)\n"
     "    <taxonomyDir>         directory with names.dmp, nodes.dmp, merged.dmp\n"
     "  Options:\n"
     "    --rank STR            comma-separated ranks to evaluate (default: species)\n"
     "    --test-type STR       read-id parsing: gtdb [default], gtdb-amgsim, cami, kapk, ...\n"
     "    --read-id-col INT     0-based read-id column (default: 1)\n"
     "    --tax-id-col INT      0-based predicted-taxid column (default: 2)\n"
     "    --score-col INT       0-based score column for the count(avg_score) cells\n"
     "                          (default: 0; point it at the real score column,\n"
     "                           e.g. 4 for Metabuli's DNA score)\n"
     "  Output: <classification.tsv>.<rank>.per_taxon.tsv",
     gradePerTaxon},

    {"grade-classification", 3,
     "grade-classification <classificationList> <mapping> <taxonomyDir> [options]\n"
     "    Grouped, multi-tool version of grade: score per-read classifications and\n"
     "    report per (group, rank) mean and SD across communities of\n"
     "    precision / sensitivity / F1.\n"
     "    <classificationList>  3-column TSV: group(tool)  community  classification-result\n"
     "    <mapping>             shared answer sheet: accession<TAB>taxid\n"
     "    <taxonomyDir>         directory with names.dmp, nodes.dmp, merged.dmp\n"
     "  Options:\n"
     "    --test-type STR       read-id parsing: gtdb [default], gtdb-amgsim, cami, hiv, ...\n"
     "    --rank STR            comma-separated ranks (default: class,order,family,genus,species)\n"
     "    --read-id-col INT     0-based read-id column (default: 1)\n"
     "    --tax-id-col INT      0-based predicted-taxid column (default: 2)\n"
     "    --skip-secondary      count only the first classification per read (GTDB)",
     gradeClassification},
};

void printUsage(const std::string &program) {
    std::cerr << "metabuli-benchtools -- standalone benchmark & grading tools\n\n";
    std::cerr << "Usage: " << program << " <command> [args...]\n\n";
    std::cerr << "Commands:\n";
    for (const auto &tool : TOOLS) {
        std::cerr << "  " << tool.name << "\n";
    }
    std::cerr << "\nRun '" << program << " <command> --help' for command-specific usage.\n";
}

} // namespace

int main(int argc, const char **argv) {
    const std::string program = "benchtools";

    if (argc < 2) {
        printUsage(program);
        return 1;
    }

    std::string command = argv[1];
    if (command == "-h" || command == "--help" || command == "help") {
        printUsage(program);
        return 0;
    }

    for (const auto &tool : TOOLS) {
        if (tool.name != command) {
            continue;
        }

        // Command-specific help.
        for (int i = 2; i < argc; ++i) {
            std::string a = argv[i];
            if (a == "-h" || a == "--help") {
                std::cerr << "Usage: " << program << " " << tool.usage << "\n";
                return 0;
            }
        }

        Parameters par;
        std::string err;
        if (!parseArguments(par, argc, argv, 2, err)) {
            std::cerr << "Error: " << err << "\n\n";
            std::cerr << "Usage: " << program << " " << tool.usage << "\n";
            return 1;
        }

        if ((int) par.filenames.size() < tool.minPositionals) {
            std::cerr << "Error: " << tool.name << " expects at least " << tool.minPositionals
                      << " positional argument(s), got " << par.filenames.size() << ".\n\n";
            std::cerr << "Usage: " << program << " " << tool.usage << "\n";
            return 1;
        }

        return tool.run(par);
    }

    std::cerr << "Error: unknown command '" << command << "'\n\n";
    printUsage(program);
    return 1;
}
