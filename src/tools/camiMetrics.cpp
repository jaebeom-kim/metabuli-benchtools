#include "camiMetrics.h"
#include "NcbiTaxonomy.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <unordered_map>
#include <unordered_set>

using namespace std;

const vector<string> & camiCanonicalRanks() {
    static const vector<string> ranks = {"superkingdom", "phylum", "class", "order",
                                         "family", "genus", "species"};
    return ranks;
}

namespace {

// Resolve `taxId`'s ancestor exactly at `rank` (0 if the lineage has no taxon
// of that rank). getTaxIdAtRank() stops at the first node whose rank is at or
// above the requested one, so the result's rank is verified before accepting.
TaxID taxIdAtRankStrict(const TaxonomyWrapper & tax, TaxID taxId,
                        const string & rank, int rankIdx) {
    if (taxId == 0 || taxId == 1 || !tax.nodeExists(taxId)) return 0;
    TaxID at = tax.getTaxIdAtRank(taxId, rank);
    if (at == 0 || at == 1 || !tax.nodeExists(at)) return 0;
    const TaxonNode * node = tax.taxonNode(at, false);
    if (node == nullptr) return 0;
    return NcbiTaxonomy::findRankIndex(tax.getString(node->rankIdx)) == rankIdx ? at : 0;
}

string fmt(double v) {
    if (std::isnan(v)) return "na";
    ostringstream oss;
    oss << std::fixed << std::setprecision(6) << v;
    return oss.str();
}

double safeDivide(double num, double den) {
    return den != 0.0 ? num / den : std::numeric_limits<double>::quiet_NaN();
}

// AMBER's f1_score(): harmonic mean, NaN when undefined.
double f1Score(double a, double b) {
    if (std::isnan(a) || std::isnan(b) || a + b <= 0.0) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    return 2.0 * a * b / (a + b);
}

// Mean and standard error of the mean (ddof=1, like pandas .mean()/.sem()).
void meanSem(const vector<double> & v, double & mean, double & sem) {
    mean = std::numeric_limits<double>::quiet_NaN();
    sem = std::numeric_limits<double>::quiet_NaN();
    if (v.empty()) return;
    double s = 0.0;
    for (double x : v) s += x;
    mean = s / (double) v.size();
    if (v.size() < 2) return;
    double ss = 0.0;
    for (double x : v) ss += (x - mean) * (x - mean);
    sem = std::sqrt(ss / (double) (v.size() - 1)) / std::sqrt((double) v.size());
}

typedef unordered_map<TaxID, long> CountMap;

// Per-read taxon assignments resolved at every canonical rank, plus the
// "deepest assigned taxon" per read used for the UniFrac mass (OPAL's
// _subtract_down() leaves each read's mass at the deepest rank it reaches).
struct RankedProfile {
    vector<CountMap> cnt;      // per rank: taxid -> #reads (cumulative profile)
    CountMap deepCnt;          // taxid -> #reads whose deepest canonical taxon it is
    long totalReads = 0;       // all graded reads (profile denominator)
};

RankedProfile buildProfile(const vector<int> & taxa, const TaxonomyWrapper & tax,
                           const vector<int> & rankIndices,
                           unordered_map<TaxID, vector<TaxID>> & cache) {
    const vector<string> & ranks = camiCanonicalRanks();
    const size_t R = ranks.size();
    RankedProfile prof;
    prof.cnt.resize(R);
    prof.totalReads = (long) taxa.size();

    // `cache` memoizes lineage-at-rank per unique input taxid.
    for (const int t : taxa) {
        auto it = cache.find(t);
        if (it == cache.end()) {
            vector<TaxID> atRanks(R, 0);
            for (size_t r = 0; r < R; r++) {
                atRanks[r] = taxIdAtRankStrict(tax, t, ranks[r], rankIndices[r]);
            }
            it = cache.emplace(t, std::move(atRanks)).first;
        }
        const vector<TaxID> & atRanks = it->second;
        int deepest = -1;
        for (size_t r = 0; r < R; r++) {
            if (atRanks[r] != 0) {
                prof.cnt[r][atRanks[r]]++;
                deepest = (int) r;
            }
        }
        if (deepest >= 0) {
            prof.deepCnt[atRanks[deepest]]++;
        }
    }
    return prof;
}

// ---------------------------------------------------------------------------
// OPAL's "UniFrac (CAMI)" (ProfilingToolsCAMI + EMDUnifrac): EMD over the tree
// spanned by both profiles' taxa across all canonical ranks, unit branch
// length per rank step, with each profile's mass placed at the deepest rank a
// read reaches and normalized to sum to 1. The unweighted variant replaces
// masses by presence/absence (of that exclusive mass) without normalization.
// ---------------------------------------------------------------------------
void computeUnifracCami(const RankedProfile & gold, const RankedProfile & pred,
                        const TaxonomyWrapper & tax, const vector<int> & rankIndices,
                        double & weighted, double & unweighted) {
    const vector<string> & ranks = camiCanonicalRanks();
    const size_t R = ranks.size();

    // Union of taxa present in either profile at any rank, with their rank level.
    unordered_map<TaxID, int> nodeRank;
    for (size_t r = 0; r < R; r++) {
        for (const auto & kv : gold.cnt[r]) nodeRank.emplace(kv.first, (int) r);
        for (const auto & kv : pred.cnt[r]) nodeRank.emplace(kv.first, (int) r);
    }

    // Nodes ordered deepest-first so ancestors are always processed after
    // their descendants (EMDUnifrac's nodes_in_order with the root last).
    vector<pair<TaxID, int>> nodes(nodeRank.begin(), nodeRank.end());
    sort(nodes.begin(), nodes.end(), [](const pair<TaxID, int> & a, const pair<TaxID, int> & b) {
        if (a.second != b.second) return a.second > b.second;
        return a.first < b.first;
    });
    unordered_map<TaxID, size_t> nodeIdx;
    nodeIdx.reserve(nodes.size());
    for (size_t i = 0; i < nodes.size(); i++) nodeIdx[nodes[i].first] = i;

    // Ancestor (nearest present taxon up the canonical ranks) and branch
    // length (# rank steps; missing intermediate ranks lengthen the branch).
    const size_t ROOT = nodes.size();
    vector<size_t> parent(nodes.size(), ROOT);
    vector<double> branchLen(nodes.size(), 0.0);
    for (size_t i = 0; i < nodes.size(); i++) {
        const TaxID t = nodes[i].first;
        const int r = nodes[i].second;
        parent[i] = ROOT;
        branchLen[i] = (double) (r + 1); // all the way to the root if no ancestor found
        for (int k = r - 1; k >= 0; k--) {
            TaxID a = taxIdAtRankStrict(tax, t, ranks[k], rankIndices[k]);
            if (a != 0) {
                auto it = nodeIdx.find(a);
                if (it != nodeIdx.end()) {
                    parent[i] = it->second;
                    branchLen[i] = (double) (r - k);
                    break;
                }
            }
        }
    }

    double goldTotal = 0.0, predTotal = 0.0;
    for (const auto & kv : gold.deepCnt) goldTotal += (double) kv.second;
    for (const auto & kv : pred.deepCnt) predTotal += (double) kv.second;

    vector<double> pw(nodes.size() + 1, 0.0), pu(nodes.size() + 1, 0.0);
    for (size_t i = 0; i < nodes.size(); i++) {
        const TaxID t = nodes[i].first;
        auto g = gold.deepCnt.find(t);
        auto p = pred.deepCnt.find(t);
        double gm = (g != gold.deepCnt.end()) ? (double) g->second : 0.0;
        double pm = (p != pred.deepCnt.end()) ? (double) p->second : 0.0;
        pw[i] = (goldTotal > 0 ? gm / goldTotal : 0.0) - (predTotal > 0 ? pm / predTotal : 0.0);
        pu[i] = (gm > 0 ? 1.0 : 0.0) - (pm > 0 ? 1.0 : 0.0);
    }

    weighted = 0.0;
    unweighted = 0.0;
    for (size_t i = 0; i < nodes.size(); i++) {
        weighted += branchLen[i] * std::fabs(pw[i]);
        unweighted += branchLen[i] * std::fabs(pu[i]);
        pw[parent[i]] += pw[i];
        pu[parent[i]] += pu[i];
    }
}

long double choose2(long long n) {
    if (n < 2) return 0.0L;
    return (long double) n * (long double) (n - 1) / 2.0L;
}

} // namespace

string computeCamiMetrics(const vector<int> & preds, const vector<int> & truths,
                          const TaxonomyWrapper & tax, bool doOpal, bool doAmber,
                          const string & outPrefix) {
    const vector<string> & ranks = camiCanonicalRanks();
    const size_t R = ranks.size();
    vector<int> rankIndices(R);
    for (size_t r = 0; r < R; r++) {
        rankIndices[r] = NcbiTaxonomy::findRankIndex(ranks[r]);
    }

    unordered_map<TaxID, vector<TaxID>> predCache, truthCache;
    RankedProfile pred = buildProfile(preds, tax, rankIndices, predCache);
    RankedProfile gold = buildProfile(truths, tax, rankIndices, truthCache);

    ostringstream summary;
    summary << std::fixed << std::setprecision(4);

    // -----------------------------------------------------------------------
    // OPAL: profile-based metrics. Abundance = % of all graded reads, so the
    // unclassified fraction shows up as missing abundance (sum_abundances < 1)
    // instead of being renormalized away.
    // -----------------------------------------------------------------------
    if (doOpal) {
        double wUnifrac, uUnifrac;
        computeUnifracCami(gold, pred, tax, rankIndices, wUnifrac, uUnifrac);

        ofstream of(outPrefix + ".opal.tsv");
        of << "#OPAL-style profiling metrics (CAMI-challenge/OPAL); abundances are"
              " fractions of all graded reads (not renormalized per rank)\n";
        of << "rank\ttp\tfp\tfn\tpurity\tcompleteness\tf1_score\tjaccard\tl1_norm\t"
              "braycurtis\tshannon_diversity\tshannon_equitability\t"
              "shannon_diversity_gs\tshannon_equitability_gs\tsum_abundances\t"
              "taxon_counts\tweighted_unifrac_cami\tunweighted_unifrac_cami\n";

        summary << "OPAL metrics (" << outPrefix << ".opal.tsv)\n";
        summary << "rank purity completeness f1 l1_norm braycurtis weighted_unifrac\n";

        const double N = (double) preds.size();
        for (size_t r = 0; r < R; r++) {
            if (gold.cnt[r].empty()) continue; // no truth at this rank

            const CountMap & gm = gold.cnt[r];
            const CountMap & pm = pred.cnt[r];

            // Presence/absence metrics over the taxa sets.
            long tp = 0;
            for (const auto & kv : pm) {
                if (gm.count(kv.first)) tp++;
            }
            const long fp = (long) pm.size() - tp;
            const long fn = (long) gm.size() - tp;
            const double purity = (tp + fp) > 0 ? (double) tp / (double) (tp + fp) : 0.0;
            const double completeness = (tp + fn) > 0 ? (double) tp / (double) (tp + fn) : 0.0;
            const double f1 = f1Score(purity, completeness);
            const long unionSize = (long) pm.size() + (long) gm.size() - tp;
            const double jaccard = unionSize > 0 ? (double) tp / (double) unionSize : 0.0;

            // Abundance metrics over the union of taxa.
            double l1 = 0.0, sumBoth = 0.0;
            for (const auto & kv : gm) {
                auto it = pm.find(kv.first);
                const double g = (double) kv.second / N;
                const double p = (it != pm.end()) ? (double) it->second / N : 0.0;
                l1 += std::fabs(g - p);
                sumBoth += g + p;
            }
            for (const auto & kv : pm) {
                if (gm.count(kv.first)) continue;
                const double p = (double) kv.second / N;
                l1 += p;
                sumBoth += p;
            }
            const double braycurtis = sumBoth > 0 ? l1 / sumBoth : 0.0;

            // Shannon index (log base e) of the predicted and true profiles.
            auto shannon = [&](const CountMap & m, double & div, double & equit) {
                div = 0.0;
                equit = 0.0;
                for (const auto & kv : m) {
                    const double p = (double) kv.second / N;
                    if (p > 0.0) div -= p * std::log(p);
                }
                if (m.size() > 1) equit = div / std::log((double) m.size());
            };
            double sDiv, sEquit, gDiv, gEquit;
            shannon(pm, sDiv, sEquit);
            shannon(gm, gDiv, gEquit);

            double sumAbundances = 0.0;
            for (const auto & kv : pm) sumAbundances += (double) kv.second / N;

            of << ranks[r] << "\t" << tp << "\t" << fp << "\t" << fn << "\t"
               << fmt(purity) << "\t" << fmt(completeness) << "\t" << fmt(f1) << "\t"
               << fmt(jaccard) << "\t" << fmt(l1) << "\t" << fmt(braycurtis) << "\t"
               << fmt(sDiv) << "\t" << fmt(sEquit) << "\t"
               << fmt(gDiv) << "\t" << fmt(gEquit) << "\t"
               << fmt(sumAbundances) << "\t" << pm.size() << "\t"
               << fmt(wUnifrac) << "\t" << fmt(uUnifrac) << "\n";

            summary << ranks[r] << " " << purity << " " << completeness << " "
                    << (std::isnan(f1) ? 0.0 : f1) << " " << l1 << " " << braycurtis
                    << " " << wUnifrac << "\n";
        }
        of.close();
    }

    // -----------------------------------------------------------------------
    // AMBER: taxonomic binning metrics ("seq" flavor; each read is one
    // sequence). At each rank, only reads whose TRUE taxon exists at that rank
    // are evaluated (AMBER joins the query with the per-rank gold standard).
    // -----------------------------------------------------------------------
    if (doAmber) {
        double wUnifrac, uUnifrac;
        computeUnifracCami(gold, pred, tax, rankIndices, wUnifrac, uUnifrac);
        (void) uUnifrac;

        ofstream af(outPrefix + ".amber.tsv");
        af << "#AMBER-style taxonomic binning metrics (CAMI-challenge/AMBER), seq flavor\n";
        af << "rank\tpercentage_of_assigned_seqs\taccuracy_seq\t"
              "precision_avg_seq\tprecision_avg_seq_sem\t"
              "recall_avg_seq\trecall_avg_seq_sem\tf1_score_seq\t"
              "precision_weighted_seq\trecall_weighted_seq\tf1_score_per_seq\t"
              "misclassification_seq\trand_index_seq\tadjusted_rand_index_seq\t"
              "unifrac_seq\n";

        ofstream bf(outPrefix + ".amber_bins.tsv");
        bf << "#AMBER-style per-bin (per-taxon) metrics\n";
        bf << "rank\ttaxid\tname\tprecision_seq\trecall_seq\t"
              "total_seq_counts\ttp_seq_counts\tseq_counts_gs\n";

        summary << "AMBER metrics (" << outPrefix << ".amber.tsv)\n";
        summary << "rank assigned% purity(avg) completeness(avg) f1 ARI accuracy\n";

        for (size_t r = 0; r < R; r++) {
            // Per-read confusion restricted to reads with a true taxon at this rank.
            unordered_map<TaxID, long> gsSize;          // true taxon -> #reads
            unordered_map<TaxID, long> binTotal, binTP; // predicted bin -> #reads / TP
            unordered_map<TaxID, unordered_map<TaxID, long>> confusion; // pred -> true -> n
            long gsCount = 0, assigned = 0;
            for (size_t j = 0; j < preds.size(); j++) {
                auto tIt = truthCache.find(truths[j]);
                const TaxID trueAt = (tIt != truthCache.end()) ? tIt->second[r] : 0;
                if (trueAt == 0) continue;
                gsCount++;
                gsSize[trueAt]++;
                auto pIt = predCache.find(preds[j]);
                const TaxID predAt = (pIt != predCache.end()) ? pIt->second[r] : 0;
                if (predAt == 0) continue;
                assigned++;
                binTotal[predAt]++;
                if (predAt == trueAt) binTP[predAt]++;
                confusion[predAt][trueAt]++;
            }
            if (gsCount == 0) continue;

            // Per-bin purity over predicted bins; per-taxon completeness over
            // gold-standard taxa (unpredicted taxa count as completeness 0).
            vector<double> binPrecision, taxonRecall;
            long long tpSum = 0, totalSum = 0;
            for (const auto & kv : binTotal) {
                auto it = binTP.find(kv.first);
                const long tp = (it != binTP.end()) ? it->second : 0;
                binPrecision.push_back((double) tp / (double) kv.second);
                tpSum += tp;
                totalSum += kv.second;
            }
            for (const auto & kv : gsSize) {
                auto it = binTP.find(kv.first);
                const long tp = (it != binTP.end()) ? it->second : 0;
                taxonRecall.push_back((double) tp / (double) kv.second);
            }

            double precAvg, precSem, recAvg, recSem;
            meanSem(binPrecision, precAvg, precSem);
            meanSem(taxonRecall, recAvg, recSem);

            const double precW = safeDivide((double) tpSum, (double) totalSum);
            const double recW = safeDivide((double) tpSum, (double) gsCount);
            const double accuracy = recW; // identical for taxonomic binning
            const double f1Avg = f1Score(precAvg, recAvg);
            const double f1W = f1Score(precW, recW);
            const double misclassification = std::isnan(precW)
                ? std::numeric_limits<double>::quiet_NaN() : 1.0 - precW;
            const double assignedPct = (double) assigned / (double) gsCount;

            // Rand index / adjusted Rand index over the (pred, true) confusion
            // counts of the assigned reads.
            long double binMappingComb = 0.0L, binComb = 0.0L, mappingComb = 0.0L;
            unordered_map<TaxID, long long> trueTotalsAssigned;
            long long nAssigned = 0;
            for (const auto & pkv : confusion) {
                long long rowSum = 0;
                for (const auto & tkv : pkv.second) {
                    binMappingComb += choose2(tkv.second);
                    trueTotalsAssigned[tkv.first] += tkv.second;
                    rowSum += tkv.second;
                }
                binComb += choose2(rowSum);
                nAssigned += rowSum;
            }
            for (const auto & kv : trueTotalsAssigned) {
                mappingComb += choose2(kv.second);
            }
            const long double nComb = choose2(nAssigned);
            double randIndex = 0.0, ari = 1.0;
            if (nComb != 0.0L) {
                randIndex = (double) ((nComb - binComb - mappingComb + 2.0L * binMappingComb) / nComb);
                const long double temp = binComb * (mappingComb / nComb);
                const long double denom = (binComb + mappingComb) / 2.0L - temp;
                ari = denom != 0.0L ? (double) ((binMappingComb - temp) / denom) : 1.0;
            } else {
                ari = 1.0;
            }

            af << ranks[r] << "\t" << fmt(assignedPct) << "\t" << fmt(accuracy) << "\t"
               << fmt(precAvg) << "\t" << fmt(precSem) << "\t"
               << fmt(recAvg) << "\t" << fmt(recSem) << "\t" << fmt(f1Avg) << "\t"
               << fmt(precW) << "\t" << fmt(recW) << "\t" << fmt(f1W) << "\t"
               << fmt(misclassification) << "\t" << fmt(randIndex) << "\t" << fmt(ari) << "\t"
               << fmt(wUnifrac) << "\n";

            // Per-bin rows: union of predicted bins and gold-standard taxa.
            unordered_set<TaxID> binUnion;
            for (const auto & kv : binTotal) binUnion.insert(kv.first);
            for (const auto & kv : gsSize) binUnion.insert(kv.first);
            vector<TaxID> binsSorted(binUnion.begin(), binUnion.end());
            sort(binsSorted.begin(), binsSorted.end());
            for (const TaxID b : binsSorted) {
                auto totIt = binTotal.find(b);
                auto tpIt = binTP.find(b);
                auto gsIt = gsSize.find(b);
                const long tot = (totIt != binTotal.end()) ? totIt->second : 0;
                const long tp = (tpIt != binTP.end()) ? tpIt->second : 0;
                const long gs = (gsIt != gsSize.end()) ? gsIt->second : 0;
                const TaxonNode * node = tax.taxonNode(b, false);
                const char * name = node ? tax.getString(node->nameIdx) : "";
                bf << ranks[r] << "\t" << b << "\t" << name << "\t"
                   << fmt(safeDivide((double) tp, (double) tot)) << "\t"
                   << fmt(safeDivide((double) tp, (double) gs)) << "\t"
                   << tot << "\t" << tp << "\t" << gs << "\n";
            }

            summary << ranks[r] << " " << assignedPct << " "
                    << (std::isnan(precAvg) ? 0.0 : precAvg) << " "
                    << (std::isnan(recAvg) ? 0.0 : recAvg) << " "
                    << (std::isnan(f1Avg) ? 0.0 : f1Avg) << " "
                    << ari << " " << (std::isnan(accuracy) ? 0.0 : accuracy) << "\n";
        }
        af.close();
        bf.close();
    }

    return summary.str();
}
