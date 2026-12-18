// grade-per-taxon: per-TRUE-taxon precision/recall of one classification result.
//
// For each rank given via --rank (e.g. species,genus), every graded read is
// resolved to its true and predicted taxon at that rank. Each true taxon then
// gets recall = TP / truth_reads and precision = TP / predicted_reads (reads
// predicted AS that taxon), plus a breakdown of where its reads went. Predicted
// taxa that are NOT in the ground truth are listed too, with the number of
// reads that leaked into them.
#include "TaxonomyWrapper.h"
#include "Parameters.h"
#include "Util.h"
#include "camiMetrics.h"

#include <algorithm>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <regex>
#include <sstream>
#include <unordered_map>
#include <vector>

using namespace std;

namespace {

struct PerTaxon {
    long truthReads = 0;     // reads whose true taxon at the rank is this taxon
    long tp = 0;             // of those, predicted as this taxon
    long fnMisassigned = 0;  // of those, predicted as some OTHER taxon at the rank
    long fnUnassigned = 0;   // of those, with no prediction at the rank
    long predictedReads = 0; // all reads predicted as this taxon (TP + inflow)
    // Read-score sums (--score-col) of each category, for "count(avg_score)".
    double tpScore = 0.0;
    double fnMisScore = 0.0;
    double fnUnScore = 0.0;
    double inflowScore = 0.0; // scores of the FP reads that leaked INTO this taxon
};

// "count(avg_score)" cell: the category's read count with the mean score of
// those reads in parentheses (count alone when the category is empty).
std::string countWithScore(long count, double scoreSum) {
    std::ostringstream oss;
    oss << count;
    if (count > 0) {
        oss << "(" << std::fixed << std::setprecision(4) << scoreSum / (double) count << ")";
    }
    return oss.str();
}

} // namespace

int gradePerTaxon(const Parameters & par) {
    const string classificationFileName = par.filenames[0];
    const string mappingFile = par.filenames[1];
    const string taxonomyDir = par.filenames[2];

    vector<string> ranks;
    if (!par.testRank.empty()) {
        ranks = Util::split(par.testRank, ",");
    } else {
        ranks = {"species"};
    }
    for (const string & rank : ranks) {
        if (NcbiTaxonomy::findRankIndex(rank) == -1) {
            cerr << "Invalid rank: " << rank << endl;
            return 1;
        }
    }

    TaxonomyWrapper tax(taxonomyDir + "/names.dmp", taxonomyDir + "/nodes.dmp",
                        taxonomyDir + "/merged.dmp", false);
    cout << "Taxonomy loaded" << endl;

    // Load the per-read answer sheet (same formats as `grade`).
    unordered_map<string, int> assacc2taxid;
    {
        ifstream map(mappingFile);
        if (!map.is_open()) {
            cerr << "Cannot open answer sheet: " << mappingFile << endl;
            return 1;
        }
        if (par.testType == "cami") {
            // #anonymous_read_id\tgenome_id\ttax_id\tread_id
            string line;
            while (getline(map, line)) {
                if (line.empty() || line[0] == '#') continue;
                vector<string> cols = Util::split(line, "\t");
                if (cols.size() < 3) continue;
                string readId = cols[0];
                size_t pos = readId.find('/');
                if (pos != string::npos) readId = readId.substr(0, pos);
                assacc2taxid[readId] = stoi(cols[2]);
            }
        } else {
            string key, value;
            while (getline(map, key, '\t')) {
                getline(map, value, '\n');
                if (par.testType != "kapk") {
                    size_t pos = key.find('.');
                    if (pos != string::npos) key = key.substr(0, pos);
                }
                assacc2taxid[key] = stoi(value);
            }
        }
    }
    cout << "Answer sheet loaded (" << assacc2taxid.size() << " entries)" << endl;

    // Load the classification result (same read-id parsing as `grade`).
    vector<int> rightAnswers;
    vector<int> classList;
    vector<float> scores;
    {
        ifstream cls(classificationFileName);
        if (!cls.is_open()) {
            cerr << "Cannot open classification result: " << classificationFileName << endl;
            return 1;
        }
        regex regex1("(GC[AF]_[0-9]+\\.[0-9]+)");
        regex assemblyAccessionNoVersion("(GC[AF]_[0-9]+)");
        smatch assacc;
        string line;
        while (getline(cls, line)) {
            if (line.empty() || line[0] == '#') continue;
            vector<string> fields = Util::split(line, "\t");
            if ((size_t) par.taxidCol >= fields.size() || !isdigit(fields[par.taxidCol][0])) continue;

            string id = fields[par.readIdCol];
            if (par.testType == "gtdb") {
                regex_search(id, assacc, regex1);
                id = assacc[0];
                size_t pos = id.find('.');
                if (pos != string::npos) id = id.substr(0, pos);
            } else if (par.testType == "gtdb-amgsim") {
                if (!regex_search(id, assacc, assemblyAccessionNoVersion)) {
                    cerr << "Cannot parse GTDB-aMGSIM read ID: " << id << endl;
                    continue;
                }
                id = assacc[0];
            } else if (par.testType == "hiv" || par.testType == "hiv-ex") {
                size_t pos = id.find('_');
                id = id.substr(0, pos);
            } else if (par.testType == "cami" || par.testType == "cami-long" || par.testType == "cami-euk") {
                size_t pos = id.find('/');
                id = id.substr(0, pos);
            } else if (par.testType == "kapk") {
                const size_t start = id.find("----");
                if (start == string::npos) { cerr << "Cannot parse KapK read ID: " << id << endl; continue; }
                const size_t accessionStart = start + 4;
                const size_t end = id.find("__", accessionStart);
                if (end == string::npos) { cerr << "Cannot parse KapK read ID: " << id << endl; continue; }
                id = id.substr(accessionStart, end - accessionStart);
            }

            rightAnswers.push_back(assacc2taxid[id]);
            classList.push_back(stoi(fields[par.taxidCol]));

            // Read score (--score-col) for the count(avg_score) cells.
            float sc = 0.0f;
            if ((size_t) par.scoreCol < fields.size()) {
                try { sc = stof(fields[par.scoreCol]); } catch (...) { sc = 0.0f; }
            }
            scores.push_back(sc);
        }
    }
    cout << "Classification results loaded (" << classList.size() << " reads)" << endl;

    for (const string & rank : ranks) {
        const int rankIdx = NcbiTaxonomy::findRankIndex(rank);

        // Resolve each read at this rank (memoized per unique taxid).
        unordered_map<TaxID, TaxID> atRankCache;
        auto atRank = [&](TaxID t) -> TaxID {
            auto it = atRankCache.find(t);
            if (it != atRankCache.end()) return it->second;
            TaxID r = taxIdAtRankStrict(tax, t, rank, rankIdx);
            atRankCache.emplace(t, r);
            return r;
        };

        unordered_map<TaxID, PerTaxon> table;
        // Where each taxon's FP inflow comes from: predicted taxon -> true taxon -> reads,
        // and where each taxon's misassigned reads go: true taxon -> predicted taxon -> reads.
        unordered_map<TaxID, unordered_map<TaxID, long>> inflowSources;
        unordered_map<TaxID, unordered_map<TaxID, long>> misassignedDest;
        long gradedReads = 0, skippedNoTruth = 0;
        for (size_t j = 0; j < classList.size(); j++) {
            const TaxID trueAt = atRank(rightAnswers[j]);
            const TaxID predAt = atRank(classList[j]);
            // Reads whose truth has no taxon at this rank are not gradable here;
            // they are skipped entirely (their predictions are not counted as inflow).
            if (trueAt == 0) { skippedNoTruth++; continue; }
            gradedReads++;
            PerTaxon & t = table[trueAt];
            t.truthReads++;
            const double sc = scores[j];
            if (predAt == 0) {
                t.fnUnassigned++;
                t.fnUnScore += sc;
            } else if (predAt == trueAt) {
                t.tp++;
                t.tpScore += sc;
                t.predictedReads++;
            } else {
                t.fnMisassigned++;
                t.fnMisScore += sc;
                PerTaxon & p = table[predAt]; // inflow into the (possibly non-truth) taxon
                p.predictedReads++;
                p.inflowScore += sc;
                inflowSources[predAt][trueAt]++;
                misassignedDest[trueAt][predAt]++;
            }
        }

        // Rows: truth taxa sorted by truth reads (desc), then non-truth taxa
        // ("not a true taxon, but reads leaked into it") by inflow (desc).
        vector<pair<TaxID, const PerTaxon *>> rows;
        rows.reserve(table.size());
        for (const auto & kv : table) rows.emplace_back(kv.first, &kv.second);
        sort(rows.begin(), rows.end(),
             [](const pair<TaxID, const PerTaxon *> & a, const pair<TaxID, const PerTaxon *> & b) {
                 const bool ta = a.second->truthReads > 0, tb = b.second->truthReads > 0;
                 if (ta != tb) return ta > tb;
                 if (ta) {
                     if (a.second->truthReads != b.second->truthReads)
                         return a.second->truthReads > b.second->truthReads;
                 } else {
                     if (a.second->predictedReads != b.second->predictedReads)
                         return a.second->predictedReads > b.second->predictedReads;
                 }
                 return a.first < b.first;
             });

        const string outPath = classificationFileName + "." + rank + ".per_taxon.tsv";
        ofstream of(outPath);
        of << "#Per-true-taxon precision/recall at rank '" << rank << "'. is_truth=N rows are\n"
              "#taxa absent from the ground truth; predicted_reads shows how many reads\n"
              "#leaked into them. Reads whose truth has no taxon at this rank are skipped.\n"
              "#TP/FN_misassigned/FN_unassigned/FP_inflow cells are count(avg_score),\n"
              "#the mean --score-col value of the reads in that category.\n";
        of << "rank\ttaxID\tname\tis_truth\ttruth_reads\tTP\tFN_misassigned\tFN_unassigned\t"
              "predicted_reads\tFP_inflow\tprecision\trecall\ttop3_fp_inflow_src\t"
              "top3_fn_misassigned_dst\n";
        of << std::fixed << std::setprecision(6);

        // "name(taxid)=reads;..." for the top-3 counterpart taxa in `m`
        // (FP-inflow sources or FN-misassignment destinations of taxon `tid`).
        auto top3 = [&](const unordered_map<TaxID, unordered_map<TaxID, long>> & m,
                        TaxID tid) -> string {
            auto it = m.find(tid);
            if (it == m.end() || it->second.empty()) return "-";
            vector<pair<TaxID, long>> src(it->second.begin(), it->second.end());
            sort(src.begin(), src.end(), [](const pair<TaxID, long> & a, const pair<TaxID, long> & b) {
                if (a.second != b.second) return a.second > b.second;
                return a.first < b.first;
            });
            ostringstream oss;
            for (size_t k = 0; k < src.size() && k < 3; k++) {
                if (k > 0) oss << ";";
                const TaxonNode * node = tax.taxonNode(src[k].first, false);
                const char * name = node ? tax.getString(node->nameIdx) : "";
                oss << name << "(" << src[k].first << ")=" << src[k].second;
            }
            return oss.str();
        };

        double precSum = 0.0, recSum = 0.0;
        long nTruthTaxa = 0, nOtherTaxa = 0, inflowOther = 0;
        for (const auto & row : rows) {
            const TaxID tid = row.first;
            const PerTaxon & t = *row.second;
            const bool isTruth = t.truthReads > 0;
            const long fpInflow = t.predictedReads - t.tp;
            const TaxonNode * node = tax.taxonNode(tid, false);
            const char * name = node ? tax.getString(node->nameIdx) : "";

            of << rank << "\t" << tid << "\t" << name << "\t" << (isTruth ? "Y" : "N") << "\t"
               << t.truthReads << "\t"
               << countWithScore(t.tp, t.tpScore) << "\t"
               << countWithScore(t.fnMisassigned, t.fnMisScore) << "\t"
               << countWithScore(t.fnUnassigned, t.fnUnScore) << "\t"
               << t.predictedReads << "\t"
               << countWithScore(fpInflow, t.inflowScore) << "\t";
            if (t.predictedReads > 0) {
                of << (double) t.tp / (double) t.predictedReads;
            } else {
                of << "na";
            }
            of << "\t";
            if (isTruth) {
                of << (double) t.tp / (double) t.truthReads;
            } else {
                of << "na";
            }
            of << "\t" << top3(inflowSources, tid) << "\t" << top3(misassignedDest, tid) << "\n";

            if (isTruth) {
                nTruthTaxa++;
                recSum += (double) t.tp / (double) t.truthReads;
                if (t.predictedReads > 0) precSum += (double) t.tp / (double) t.predictedReads;
                // taxa never predicted contribute precision 0 to the macro average
            } else {
                nOtherTaxa++;
                inflowOther += t.predictedReads;
            }
        }
        of.close();

        cout << "\n" << rank << " (" << outPath << ")" << endl;
        cout << "  graded reads: " << gradedReads
             << " (skipped, no truth at rank: " << skippedNoTruth << ")" << endl;
        cout << "  true taxa: " << nTruthTaxa;
        if (nTruthTaxa > 0) {
            cout << std::fixed << std::setprecision(4)
                 << "  macro precision: " << precSum / (double) nTruthTaxa
                 << "  macro recall: " << recSum / (double) nTruthTaxa;
        }
        cout << endl;
        cout << "  non-truth taxa receiving reads: " << nOtherTaxa
             << " (reads leaked into them: " << inflowOther << ")" << endl;
    }

    return 0;
}
