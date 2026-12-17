// OPAL- and AMBER-style evaluation of per-read classifications, re-implemented
// in C++ from the CAMI-challenge reference tools:
//   OPAL  (https://github.com/CAMI-challenge/OPAL)  -- taxonomic profiling metrics
//   AMBER (https://github.com/CAMI-challenge/AMBER) -- taxonomic binning metrics
//
// Both take the per-read (predicted taxid, true taxid) pairs that `grade`
// already collects. For OPAL, the reads are first converted into CAMI-style
// relative-abundance profiles (percentage of all graded reads per taxon, per
// rank); for AMBER, each taxon at each rank is treated as a bin and reads as
// the binned items (the "seq" flavor of AMBER's metrics; no base-pair lengths
// are available here).
#ifndef BENCHTOOLS_CAMI_METRICS_H
#define BENCHTOOLS_CAMI_METRICS_H

#include "TaxonomyWrapper.h"

#include <string>
#include <vector>

// The canonical CAMI ranks, shallowest first. "strain" is omitted because NCBI
// taxonomies do not provide a reliable strain rank.
const std::vector<std::string> & camiCanonicalRanks();

// Resolve `taxId`'s ancestor exactly at `rank` (0 if the lineage has no taxon
// of that rank). `rankIdx` must be NcbiTaxonomy::findRankIndex(rank).
TaxID taxIdAtRankStrict(const TaxonomyWrapper & tax, TaxID taxId,
                        const std::string & rank, int rankIdx);

// Compute OPAL and/or AMBER metrics for one classification result.
// `preds`/`truths` hold the per-read predicted and true taxids (0/1 = unclassified).
// Writes <outPrefix>.opal.tsv, <outPrefix>.amber.tsv and <outPrefix>.amber_bins.tsv
// (only for the enabled tools) and returns a human-readable summary for stdout.
std::string computeCamiMetrics(const std::vector<int> & preds,
                               const std::vector<int> & truths,
                               const TaxonomyWrapper & tax,
                               bool doOpal, bool doAmber,
                               const std::string & outPrefix);

#endif // BENCHTOOLS_CAMI_METRICS_H
