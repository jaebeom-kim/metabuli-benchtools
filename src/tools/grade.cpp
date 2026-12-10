#include "TaxonomyWrapper.h"
#include "Parameters.h"
#include "Util.h"
#include "gradeCommon.h"
#include "camiMetrics.h"

#include <string>
#include <iostream>
#include <regex>
#include <cstdint>
#include <cstring>
#include <cstdlib>
#include <cmath>
#include <algorithm>
#include <iomanip>

#ifdef OPENMP
#include <omp.h>
#endif

using namespace std;

struct GradeResult{
    unordered_map<string, CountAtRank> countsAtRanks;
    string path;
    // --score-summary: per rank, per classified taxon at that rank (the taxon a
    // read was assigned to), the read-score sum and count, split by TP / FP.
    // Keyed rank -> taxon -> value.
    unordered_map<string, unordered_map<TaxID, double>> tpTaxonScoreSum, fpTaxonScoreSum;
    unordered_map<string, unordered_map<TaxID, long>>   tpTaxonScoreN,   fpTaxonScoreN;
    // --rank reports: FN reads have no valid prediction at the rank, so they are
    // keyed by the true taxon at that rank (rank -> taxon -> value).
    unordered_map<string, unordered_map<TaxID, double>> fnTaxonScoreSum;
    unordered_map<string, unordered_map<TaxID, long>>   fnTaxonScoreN;
    // FP reads keyed by the TRUE taxon at the rank (which taxon the misclassified
    // read really came from) — used by the difficulty report and the
    // fp_by_truth report. TP/FN by true taxon are already available above
    // (tpTaxonScoreN keys TP by its correct taxon, fnTaxonScoreN keys FN by the
    // true taxon). Keyed rank -> taxon -> value.
    unordered_map<string, unordered_map<TaxID, double>> fpByTruthSum;
    unordered_map<string, unordered_map<TaxID, long>>   fpByTruthN;
};

// Two-level score summary: average the score within each taxon, then take the
// mean and sample SD ACROSS those per-taxon averages (each taxon weighted
// equally). `sum`/`cnt` map taxon -> score sum / read count for one rank.
static void macroScore(const unordered_map<TaxID, double> & sum,
                       const unordered_map<TaxID, long> & cnt,
                       double & mean, double & sd, long & nTaxa) {
    vector<double> avgs;
    avgs.reserve(sum.size());
    for (const auto & kv : sum) {
        auto it = cnt.find(kv.first);
        long c = (it == cnt.end()) ? 0 : it->second;
        if (c > 0) avgs.push_back(kv.second / (double) c);
    }
    nTaxa = (long) avgs.size();
    mean = 0.0; sd = 0.0;
    if (avgs.empty()) return;
    for (double a : avgs) mean += a;
    mean /= (double) avgs.size();
    if (avgs.size() < 2) return;
    double ss = 0.0;
    for (double a : avgs) ss += (a - mean) * (a - mean);
    sd = std::sqrt(ss / (double) (avgs.size() - 1));
}

// Write a Kraken/Metabuli-style hierarchical report from per-taxon read counts.
// `taxonCount` / `taxonScoreSum` are keyed by the leaf taxon (the tested rank);
// counts and score sums are rolled up the lineage to clade totals, then the tree
// is emitted depth-first from the root, indented by depth, siblings ordered by
// descending clade count. Column layout matches Metabuli's classify _report.tsv:
//   clade_proportion  clade_count  taxon_count  avg_score  rank  taxID  name
static void writeTaxonomicReport(const string & path,
                                 TaxonomyWrapper & tax,
                                 const unordered_map<TaxID, vector<TaxID>> & parentToChildren,
                                 const unordered_map<TaxID, long> & taxonCount,
                                 const unordered_map<TaxID, double> & taxonScoreSum) {
    unordered_map<TaxID, long>   cladeCount;
    unordered_map<TaxID, double> cladeScoreSum;
    long total = 0;
    for (const auto & kv : taxonCount) {
        const TaxID leaf = kv.first;
        const long c = kv.second;
        if (c <= 0) continue;
        double s = 0.0;
        auto sit = taxonScoreSum.find(leaf);
        if (sit != taxonScoreSum.end()) s = sit->second;
        total += c;
        cladeCount[leaf] += c;
        cladeScoreSum[leaf] += s;
        if (tax.nodeExists(leaf)) {
            const TaxonNode * node = tax.taxonNode(leaf);
            while (node->parentTaxId != node->taxId && tax.nodeExists(node->parentTaxId)) {
                node = tax.taxonNode(node->parentTaxId);
                cladeCount[node->taxId]    += c;
                cladeScoreSum[node->taxId] += s;
            }
        }
    }

    ofstream rf(path);
    rf << "#clade_proportion\tclade_count\ttaxon_count\tavg_score\trank\ttaxID\tname\n";
    if (total == 0) { rf.close(); return; }
    rf << std::fixed << std::setprecision(4);

    // Depth-first from the root (taxID 1). Push children in ascending clade
    // count so the largest is popped (and printed) first.
    vector<pair<TaxID, int>> stack;
    stack.emplace_back(1, 0);
    while (!stack.empty()) {
        const TaxID tid = stack.back().first;
        const int depth = stack.back().second;
        stack.pop_back();
        auto ccIt = cladeCount.find(tid);
        if (ccIt == cladeCount.end() || ccIt->second <= 0) continue;
        const long cc = ccIt->second;
        long tc = 0;
        auto tcIt = taxonCount.find(tid);
        if (tcIt != taxonCount.end()) tc = tcIt->second;
        double avg = 0.0;
        auto csIt = cladeScoreSum.find(tid);
        if (csIt != cladeScoreSum.end()) avg = csIt->second / (double) cc;
        const TaxonNode * node = tax.taxonNode(tid, false);
        const char * rank = node ? tax.getString(node->rankIdx) : "no rank";
        const char * name = node ? tax.getString(node->nameIdx) : "";
        rf << 100.0 * (double) cc / (double) total << "\t" << cc << "\t" << tc << "\t"
           << avg << "\t" << rank << "\t" << tid << "\t"
           << string(2 * depth, ' ') << name << "\n";
        auto chIt = parentToChildren.find(tid);
        if (chIt != parentToChildren.end()) {
            vector<pair<TaxID, long>> kids;
            for (const TaxID k : chIt->second) {
                auto it = cladeCount.find(k);
                if (it != cladeCount.end() && it->second > 0) kids.emplace_back(k, it->second);
            }
            sort(kids.begin(), kids.end(),
                 [](const pair<TaxID, long> & a, const pair<TaxID, long> & b) { return a.second < b.second; });
            for (const auto & k : kids) stack.emplace_back(k.first, depth + 1);
        }
    }
    rf.close();
}

// Write a hierarchical "difficulty" report: every misclassified read (FP or FN)
// attributed to its TRUE taxon, so you can see which taxa are hard to classify.
// TP/FP/FN counts (all keyed by true taxon) are rolled up the lineage; each node
// shows clade totals and error_rate = (FP+FN)/total. Emitted depth-first from the
// root, siblings ordered by difficulty (error rate, then size) so the hardest
// lineages float to the top. `minReads` demotes tiny-sample taxa whose rate is
// noise (e.g. 2 reads, both wrong -> 100%).
static void writeDifficultyReport(const string & path,
                                  TaxonomyWrapper & tax,
                                  const unordered_map<TaxID, vector<TaxID>> & parentToChildren,
                                  const unordered_map<TaxID, long> & tpByTruth,
                                  const unordered_map<TaxID, long> & fpByTruth,
                                  const unordered_map<TaxID, long> & fnByTruth,
                                  long minReads) {
    unordered_map<TaxID, long> cTP, cFP, cFN;
    auto rollup = [&](const unordered_map<TaxID, long> & src, unordered_map<TaxID, long> & dst) {
        for (const auto & kv : src) {
            const TaxID leaf = kv.first;
            const long c = kv.second;
            if (c <= 0) continue;
            dst[leaf] += c;
            if (tax.nodeExists(leaf)) {
                const TaxonNode * node = tax.taxonNode(leaf);
                while (node->parentTaxId != node->taxId && tax.nodeExists(node->parentTaxId)) {
                    node = tax.taxonNode(node->parentTaxId);
                    dst[node->taxId] += c;
                }
            }
        }
    };
    rollup(tpByTruth, cTP);
    rollup(fpByTruth, cFP);
    rollup(fnByTruth, cFN);

    auto at = [](const unordered_map<TaxID, long> & m, TaxID t) -> long {
        auto it = m.find(t); return it == m.end() ? 0 : it->second;
    };
    auto total  = [&](TaxID t) -> long { return at(cTP, t) + at(cFP, t) + at(cFN, t); };
    auto errors = [&](TaxID t) -> long { return at(cFP, t) + at(cFN, t); };

    ofstream rf(path);
    rf << "#error_rate\ttotal\tTP\tFP\tFN\trank\ttaxID\tname\n";
    if (total(1) == 0) { rf.close(); return; }
    rf << std::fixed << std::setprecision(4);

    vector<pair<TaxID, int>> stack;
    stack.emplace_back(1, 0);
    while (!stack.empty()) {
        const TaxID tid = stack.back().first;
        const int depth = stack.back().second;
        stack.pop_back();
        const long tot = total(tid);
        if (tot <= 0) continue;
        const long tp = at(cTP, tid), fp = at(cFP, tid), fn = at(cFN, tid);
        const double rate = (double) (fp + fn) / (double) tot;
        const TaxonNode * node = tax.taxonNode(tid, false);
        const char * rank = node ? tax.getString(node->rankIdx) : "no rank";
        const char * name = node ? tax.getString(node->nameIdx) : "";
        rf << rate << "\t" << tot << "\t" << tp << "\t" << fp << "\t" << fn << "\t"
           << rank << "\t" << tid << "\t" << string(2 * depth, ' ') << name << "\n";
        auto chIt = parentToChildren.find(tid);
        if (chIt != parentToChildren.end()) {
            vector<TaxID> kids;
            for (const TaxID k : chIt->second) if (total(k) > 0) kids.push_back(k);
            // Ascending difficulty so the hardest child is popped (printed) first.
            sort(kids.begin(), kids.end(), [&](TaxID a, TaxID b) {
                const long ta = total(a), tb = total(b);
                const bool qa = ta >= minReads, qb = tb >= minReads;
                if (qa != qb) return qa < qb; // below-threshold taxa are "less difficult"
                const double ra = (double) errors(a) / (double) ta;
                const double rb = (double) errors(b) / (double) tb;
                if (ra != rb) return ra < rb;
                return ta < tb;
            });
            for (const TaxID k : kids) stack.emplace_back(k, depth + 1);
        }
    }
    rf.close();
}

struct Score2{
    Score2(int tf, std::string rank, float score) : tf(tf), rank(rank), score(score) { }
    int tf; // 1 = t, 2 = f
    std::string rank;
    float score;
};

int grade(const Parameters &par) {

    const string readClassificationFileList = par.filenames[0];
    const string mappingFileList = par.filenames[1];
    const string taxonomy = par.filenames[2];

    // Parse ranks
    vector<string> ranks;
    if (!par.testRank.empty()) {
        ranks = Util::split(par.testRank, ",");
    } else {
        ranks = {"class", "order", "family", "genus", "species"};
    }

    // Parse print columns
    vector<string> printColumns;
    vector<size_t> printColumnsIdx;
    if (!par.printColumns.empty()) {
        printColumns = Util::split(par.printColumns, ",");
        // stoi
        for (const auto &printColumn : printColumns) {
            printColumnsIdx.push_back(stoi(printColumn));
        }
    }

    // Load Taxonomy
    string names = taxonomy + "/names.dmp";
    string nodes = taxonomy + "/nodes.dmp";
    string merged = taxonomy + "/merged.dmp";
    
    

    // Load mapping file names
    ifstream mappingFileListFile;
    mappingFileListFile.open(mappingFileList);
    string eachLine;
    vector<string> mappingFileNames;
    if (mappingFileListFile.is_open()) {
        while (getline(mappingFileListFile, eachLine)) {
            mappingFileNames.push_back(eachLine);
        }
    } else {
        cerr << "Cannot open file for mapping file list" << endl;
    }
    cout << "Answer sheet loaded" << endl;

    // Load classification file names
    ifstream readClassificationFileListFile;
    readClassificationFileListFile.open(readClassificationFileList);
    vector<string> readClassificationFileNames;
    if (readClassificationFileListFile.is_open()) {
        while (getline(readClassificationFileListFile, eachLine)) {
            readClassificationFileNames.push_back(eachLine);
        }
    } else {
        cerr << "Cannot open file for read classification file list" << endl;
    }
    cout << "Classification results loaded" << endl;

    size_t numberOfFiles = readClassificationFileNames.size();
    vector<GradeResult> results;
    results.resize(numberOfFiles);

#ifdef OPENMP
    omp_set_num_threads(par.threads);
#endif

#pragma omp parallel default(none), shared(results, ranks, numberOfFiles, mappingFileNames, readClassificationFileNames,\
par, cout, printColumnsIdx, cerr, names, nodes, merged)
    {
        // Grade each file
        unordered_map<string, int> assacc2taxid;
        vector<int> rightAnswers;
        vector<int> classList;
        vector<string> readIds;
        vector<float> scores;
        string mappingFile;
        string readClassificationFileName;

        vector<string> ranks_local = ranks;

        // --rank reports: emit per-taxon TP/FP/FN summaries when the user asked
        // for specific ranks (i.e. --rank was passed).
        const bool writeReports = !par.testRank.empty();

        // Per-read TP/FP/FN dumps are written when column indices are requested
        // (--print-cols) and/or the true taxid columns are requested
        // (--print-correct-taxid).
        const bool printCorrect = par.printCorrectTaxid;
        const bool writePerReadFiles = !printColumnsIdx.empty() || printCorrect;

        TaxonomyWrapper ncbiTaxonomy(names, nodes, merged, false);
        cout << "Taxonomy loaded" << endl;

        // Parent -> children adjacency, built once per thread, for the
        // hierarchical --rank reports.
        unordered_map<TaxID, vector<TaxID>> parentToChildren;
        if (writeReports) {
            parentToChildren = ncbiTaxonomy.getParentToChildren();
        }

        // Print scores of TP and FP
        unordered_map<string, vector<size_t>> rank2TpIdx;
        unordered_map<string, vector<size_t>> rank2FpIdx;
        unordered_map<string, vector<size_t>> rank2FnIdx;
        vector<vector<string>> idx2values;
        if (writePerReadFiles){
            for (const auto & rank : ranks_local) {
                rank2TpIdx[rank] = vector<size_t>();
                rank2FpIdx[rank] = vector<size_t>();
                rank2FnIdx[rank] = vector<size_t>();
            }
        }

#pragma omp for schedule(dynamic)
        for (size_t i = 0; i < numberOfFiles; ++i) {
            // Initialize
            assacc2taxid.clear();
            rightAnswers.clear();
            classList.clear();
            readIds.clear();
            scores.clear();
            if (writePerReadFiles){
                for (const auto & rank : ranks_local) {
                    rank2TpIdx[rank].clear();
                    rank2FpIdx[rank].clear();
                    rank2FnIdx[rank].clear();
                }
            }
            mappingFile = mappingFileNames[i];
            readClassificationFileName = readClassificationFileNames[i];

            // Load the mapping file (answer sheet) (accession to taxID)
            string key, value;
            ifstream map;
            map.open(mappingFile);
            if (map.is_open()) {
                if (par.testType == "cami") {
                    // CAMI gold-standard read mapping:
                    // #anonymous_read_id\tgenome_id\ttax_id\tread_id
                    string mappingLine;
                    while (getline(map, mappingLine)) {
                        if (mappingLine.empty() || mappingLine[0] == '#') {
                            continue; // skip header/comment lines
                        }
                        vector<string> cols = Util::split(mappingLine, "\t");
                        if (cols.size() < 3) {
                            continue;
                        }
                        // key = anonymous_read_id (strip pair suffix to match the
                        // classification-side ID parsing), value = tax_id (col 3)
                        string readId = cols[0];
                        size_t pos = readId.find('/');
                        if (pos != string::npos) {
                            readId = readId.substr(0, pos);
                        }
                        assacc2taxid[readId] = stoi(cols[2]);
                    }
                } else {
                    while (getline(map, key, '\t')) {
                        getline(map, value, '\n');
                        if (par.testType != "kapk") {
                            // remove version number
                            size_t pos = key.find('.');
                            if (pos != string::npos) {
                                key = key.substr(0, pos);
                            }
                        }
                        assacc2taxid[key] = stoi(value);
                    }
                }
            } else {
                cout << "Cannot open file for answer" << endl;
            }
            map.close();

            // Load classification results
            string resultLine;
            ifstream readClassification;
            readClassification.open(readClassificationFileName);
            vector<string> fields;
            string field;
            int classInt;

            vector<Score2> tpOrFp;
            regex regex1("(GC[AF]_[0-9]+\\.[0-9]+)");
            regex assemblyAccessionNoVersion("(GC[AF]_[0-9]+)");
            smatch assacc;
            size_t numberOfClassifications = 0;
            unordered_map<string, int> observed;
            while (getline(readClassification, resultLine, '\n')) {
                // skip line starting with '#'
                if (resultLine.empty() || resultLine[0] == '#') {
                    continue;
                }

                // Parse classification result
                fields = Util::split(resultLine, "\t");

                // Skip the line if it is not a classification result
                if (!isdigit(fields[par.taxidCol][0])) {
                    continue;
                }

      
                
                string id = fields[par.readIdCol];
                string fullId = id;
                if (par.testType == "gtdb") {
                    regex_search(id, assacc, regex1);
                    id = assacc[0];
                    // remove version number
                    size_t pos = id.find('.');
                    if (pos != string::npos) {
                        id = id.substr(0, pos);
                    }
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
                } else if (par.testType == "over") {
                    regex_search(id, assacc, regex1);
                    id = assacc[0];
                } else if (par.testType == "kapk") {
                    const size_t start = id.find("----");
                    if (start == string::npos) {
                        cerr << "Cannot parse KapK read ID: " << id << endl;
                        continue;
                    }
                    const size_t accessionStart = start + 4;
                    const size_t end = id.find("__", accessionStart);
                    if (end == string::npos) {
                        cerr << "Cannot parse KapK read ID: " << id << endl;
                        continue;
                    }
                    id = id.substr(accessionStart, end - accessionStart);
                }

                classInt = stoi(fields[par.taxidCol]);

                // Skip if the read is already classified
                if (par.skipSecondary == 1) {
                    size_t pos = fullId.find('/');
                    fullId = fullId.substr(0, pos);
                    if (par.testType != "gtdb" && par.testType != "gtdb-amgsim") {
                        cerr << "skipSecondary is only available for GTDB" << endl;
                        exit(1);
                    }
                    if (observed.find(fullId) == observed.end()) { // first observation
                        if (classInt != 0) { // classified
                            observed[fullId] = 1;
                        } else { // not classified
                            observed[fullId] = 0;
                            continue;
                        }
                    } else { // second observation
                        if (observed[fullId] == 1) { // already classified
                            continue;
                        } 
                    }
                }
                
                readIds.push_back(fullId);
                
                // Read ID -> right answer
                rightAnswers.push_back(assacc2taxid[id]);

                // Read classification
                
                classList.push_back(classInt);
                if (classInt != 0) {
                    numberOfClassifications++;
                }

                // Read score (kept in lockstep with classList) for --score-summary/--score-hist/--rank reports
                if (par.scoreSummary || par.scoreHist || writeReports) {
                    float sc = 0.0f;
                    if ((size_t) par.scoreCol < fields.size()) {
                        try { sc = stof(fields[par.scoreCol]); } catch (...) { sc = 0.0f; }
                    }
                    scores.push_back(sc);
                }

                // Read column for printing (guard against short lines, e.g.
                // unclassified reads that have fewer columns than requested)
                if (!printColumnsIdx.empty()) {
                    vector<string> values;
                    for (const auto &idx: printColumnsIdx) {
                        values.push_back(idx < fields.size() ? fields[idx] : string());
                    }
                    idx2values.push_back(values);
                }
            }
            readClassification.close();

            // Score the classification
            char p;
            for (size_t j = 0; j < classList.size(); j++) {
                if (par.verbosity == 3) cout << readIds[j] << " " << classList[j] << " " << rightAnswers[j];
                for (const string &rank: ranks_local) {
                    if (par.testType == "over") {
                        p = compareTaxon_overclassification(classList[j], rightAnswers[j], ncbiTaxonomy,
                                                            results[i].countsAtRanks[rank], rank);
                    } else if(par.testType == "hiv-ex"){
                        p = compareTaxon_hivExclusion(classList[j], 11676, results[i].countsAtRanks[rank]);
                    } else if (par.testType == "cami-euk"){
                        p = compareTaxonAtRank_CAMI_euk(classList[j], rightAnswers[j], ncbiTaxonomy,
                                                        results[i].countsAtRanks[rank], rank);
                    } else {
                        p = compareTaxonAtRank_CAMI(classList[j], rightAnswers[j], ncbiTaxonomy,
                                                         results[i].countsAtRanks[rank], rank);
                    }
                    if (writePerReadFiles) {
                        if (p == 'O') rank2TpIdx[rank].push_back(j);
                        else if (p == 'X') rank2FpIdx[rank].push_back(j);
                        else if (p == 'N') rank2FnIdx[rank].push_back(j);
                    }
                    if (par.scoreSummary || par.scoreHist || writeReports) {
                        if (p == 'O' || p == 'X') {
                            // TP/FP: group by the taxon the read was classified to at this rank.
                            TaxID predAtRank = ncbiTaxonomy.getTaxIdAtRank(classList[j], rank);
                            if (predAtRank != 0) {
                                if (p == 'O') {
                                    results[i].tpTaxonScoreSum[rank][predAtRank] += scores[j];
                                    results[i].tpTaxonScoreN[rank][predAtRank]++;
                                } else { // 'X'
                                    results[i].fpTaxonScoreSum[rank][predAtRank] += scores[j];
                                    results[i].fpTaxonScoreN[rank][predAtRank]++;
                                    // Also attribute the FP to its true taxon
                                    // (difficulty and fp_by_truth reports).
                                    if (writeReports && rightAnswers[j] > 0) {
                                        TaxID trueAtRank = ncbiTaxonomy.getTaxIdAtRank(rightAnswers[j], rank);
                                        if (trueAtRank != 0) {
                                            results[i].fpByTruthSum[rank][trueAtRank] += scores[j];
                                            results[i].fpByTruthN[rank][trueAtRank]++;
                                        }
                                    }
                                }
                            }
                        } else if (p == 'N' && writeReports) {
                            // FN: no valid prediction at this rank, so group by the true taxon.
                            if (rightAnswers[j] > 0) {
                                TaxID trueAtRank = ncbiTaxonomy.getTaxIdAtRank(rightAnswers[j], rank);
                                if (trueAtRank != 0) {
                                    results[i].fnTaxonScoreSum[rank][trueAtRank] += scores[j];
                                    results[i].fnTaxonScoreN[rank][trueAtRank]++;
                                }
                            }
                        }
                    }
                    if (par.verbosity == 3) cout << " " << p;
                }
                if (par.verbosity == 3) cout << endl;
            }

            // Calculate the scores
            for (const string &rank: ranks_local) {
                results[i].countsAtRanks[rank].calculate();
            }

            // OPAL/AMBER-style evaluation over the canonical CAMI ranks.
            // Writes .opal.tsv / .amber.tsv / .amber_bins.tsv next to the
            // classification result; the stdout summary is printed below.
            string camiSummary;
            if (par.opal || par.amber) {
                camiSummary = computeCamiMetrics(classList, rightAnswers, ncbiTaxonomy,
                                                 par.opal, par.amber,
                                                 readClassificationFileName);
            }

            // Write per-file, per-rank histograms of per-taxon average scores
            // (TP and FP), binned over [0,1].
            if (par.scoreHist) {
                int nbins = par.scoreBins > 0 ? par.scoreBins : 20;
                auto binify = [&](const unordered_map<TaxID, double> & sum,
                                  const unordered_map<TaxID, long> & cnt,
                                  vector<long> & bins) {
                    for (const auto & kv : sum) {
                        auto it = cnt.find(kv.first);
                        long c = (it == cnt.end()) ? 0 : it->second;
                        if (c <= 0) continue;
                        double avg = kv.second / (double) c;
                        if (avg < 0.0) avg = 0.0;
                        if (avg > 1.0) avg = 1.0;
                        int b = (int) (avg * nbins);
                        if (b >= nbins) b = nbins - 1;
                        bins[b]++;
                    }
                };
                for (const string & rank : ranks_local) {
                    vector<long> tpBins(nbins, 0), fpBins(nbins, 0);
                    binify(results[i].tpTaxonScoreSum[rank], results[i].tpTaxonScoreN[rank], tpBins);
                    binify(results[i].fpTaxonScoreSum[rank], results[i].fpTaxonScoreN[rank], fpBins);
                    ofstream hf(readClassificationFileName + "." + rank + ".scorehist.tsv");
                    hf << "bin_lo\tbin_hi\tTP_taxa\tFP_taxa\n";
                    for (int b = 0; b < nbins; b++) {
                        hf << (double) b / nbins << "\t" << (double) (b + 1) / nbins << "\t"
                           << tpBins[b] << "\t" << fpBins[b] << "\n";
                    }
                    hf.close();
                }
            }

            // Write per-file, per-rank hierarchical TP/FP/FN reports (Metabuli
            // classify _report.tsv layout). TP/FP are keyed by the predicted
            // taxon at the rank, FN by the true taxon; counts are rolled up the
            // taxonomy and emitted as an indented tree.
            if (writeReports) {
                for (const string & rank : ranks_local) {
                    writeTaxonomicReport(readClassificationFileName + "." + rank + ".tp_report.tsv",
                                         ncbiTaxonomy, parentToChildren,
                                         results[i].tpTaxonScoreN[rank], results[i].tpTaxonScoreSum[rank]);
                    writeTaxonomicReport(readClassificationFileName + "." + rank + ".fp_report.tsv",
                                         ncbiTaxonomy, parentToChildren,
                                         results[i].fpTaxonScoreN[rank], results[i].fpTaxonScoreSum[rank]);
                    // Same FP reads, but keyed by their TRUE taxon (which taxa are
                    // being missed / mislabelled), not the wrongly predicted one.
                    writeTaxonomicReport(readClassificationFileName + "." + rank + ".fp_by_truth_report.tsv",
                                         ncbiTaxonomy, parentToChildren,
                                         results[i].fpByTruthN[rank], results[i].fpByTruthSum[rank]);
                    writeTaxonomicReport(readClassificationFileName + "." + rank + ".fn_report.tsv",
                                         ncbiTaxonomy, parentToChildren,
                                         results[i].fnTaxonScoreN[rank], results[i].fnTaxonScoreSum[rank]);
                    // Per-true-taxon difficulty: every error (FP+FN) attributed
                    // to the taxon the read really came from.
                    writeDifficultyReport(readClassificationFileName + "." + rank + ".difficulty_report.tsv",
                                          ncbiTaxonomy, parentToChildren,
                                          results[i].tpTaxonScoreN[rank], results[i].fpByTruthN[rank],
                                          results[i].fnTaxonScoreN[rank], 10);
                }
            }

            // Write the per-read values of TP, FP, and FN. Each line holds the
            // requested --print-cols values (if any) followed, when
            // --print-correct-taxid is set, by the true taxid and the true taxid
            // at the graded rank.
            if (writePerReadFiles) {
                for (const string & rank : ranks_local) {
                    auto writeCategory = [&](const string & suffix, const vector<size_t> & idxs) {
                        ofstream f(readClassificationFileName + "." + rank + "." + suffix);
                        for (const auto & idx : idxs) {
                            if (!printColumnsIdx.empty()) {
                                for (const auto & value : idx2values[idx]) {
                                    f << value << "\t";
                                }
                            }
                            if (printCorrect) {
                                const TaxID correct = rightAnswers[idx];
                                const TaxID correctAtRank =
                                    (correct > 0 && ncbiTaxonomy.nodeExists(correct))
                                        ? ncbiTaxonomy.getTaxIdAtRank(correct, rank) : 0;
                                f << correct << "\t" << correctAtRank << "\t";
                            }
                            f << "\n";
                        }
                        f.close();
                    };
                    writeCategory("tp", rank2TpIdx[rank]);
                    writeCategory("fp", rank2FpIdx[rank]);
                    writeCategory("fn", rank2FnIdx[rank]);
                }
            }


            #pragma omp critical
            {   
                // Print Grade Result of each file
                cout << readClassificationFileName << endl;
                cout << "The number of reads: " << rightAnswers.size() << endl;
                cout << "The number of reads classified: " << numberOfClassifications << endl;
                for (const string &rank: ranks_local) {
                    cout << rank << " " << results[i].countsAtRanks[rank].total << " "
                         << results[i].countsAtRanks[rank].TP + results[i].countsAtRanks[rank].FP << " "
                         << results[i].countsAtRanks[rank].TP << " " << results[i].countsAtRanks[rank].FP << " "
                         << results[i].countsAtRanks[rank].precision << " "
                         << results[i].countsAtRanks[rank].sensitivity << " " << results[i].countsAtRanks[rank].f1 << endl;
                }
                if (par.scoreSummary) {
                    for (const string &rank: ranks_local) {
                        double tpMean, tpSd, fpMean, fpSd; long tpG, fpG;
                        macroScore(results[i].tpTaxonScoreSum[rank], results[i].tpTaxonScoreN[rank], tpMean, tpSd, tpG);
                        macroScore(results[i].fpTaxonScoreSum[rank], results[i].fpTaxonScoreN[rank], fpMean, fpSd, fpG);
                        cout << rank << " TPscore " << tpMean << " sd " << tpSd << " (" << tpG << " taxa)"
                             << " FPscore " << fpMean << " sd " << fpSd << " (" << fpG << " taxa)" << endl;
                    }
                }
                if (!camiSummary.empty()) {
                    cout << camiSummary;
                }
                cout << endl;
            }
        }
    } // End of parallel region

    cout << "Rank\t";
    for (size_t i = 0; i < results.size(); i++) {
        cout << "Precision\tSensitivity\tF1\t";
    }
    cout << endl;
    for (const string &rank: ranks) {
        cout << rank << "\t";
        for (auto & result : results) {
            cout << result.countsAtRanks[rank].precision << "\t" << result.countsAtRanks[rank].sensitivity
                 << "\t" << result.countsAtRanks[rank].f1 << "\t";
        }
        cout << endl;
    }

    if (par.scoreSummary) {
        cout << "\nRank\t";
        for (size_t i = 0; i < results.size(); i++) cout << "TPscore_mean\tTPscore_sd\tFPscore_mean\tFPscore_sd\t";
        cout << endl;
        for (const string &rank: ranks) {
            cout << rank << "\t";
            for (auto & result : results) {
                double tpMean, tpSd, fpMean, fpSd; long tpG, fpG;
                macroScore(result.tpTaxonScoreSum[rank], result.tpTaxonScoreN[rank], tpMean, tpSd, tpG);
                macroScore(result.fpTaxonScoreSum[rank], result.fpTaxonScoreN[rank], fpMean, fpSd, fpG);
                cout << tpMean << "\t" << tpSd << "\t" << fpMean << "\t" << fpSd << "\t";
            }
            cout << endl;
        }
    }
    return 0;
}

char compareTaxonAtRank_CAMI(TaxID shot, TaxID target, const TaxonomyWrapper & ncbiTaxonomy, CountAtRank & count,
                             const string & rank) {
    if (rank == "subspecies") {
        // Do not count if the rank of target is higher than current rank
        // current rank is subspecies
        // the rank of target is subspecies


        // False negative; no classification or meaningless classification
        if (shot == 1 || shot == 0) {
            count.FN ++;
            count.total ++;
            return 'N';
        }

        // False negative if the rank of shot is higher than current rank
        const TaxonNode * shotNode = ncbiTaxonomy.taxonNode(shot);
        if (strcmp(ncbiTaxonomy.getString(shotNode->rankIdx), "no rank") != 0) { // no rank is subspecies
            // cout << ncbiTaxonomy.getString(shotNode->rankIdx) << endl;
            count.FN ++;
            count.total ++;
            return 'N';
        }

        count.total++;
        if(shot == target){
            count.TP++;
            return 'O';
        } else {
            count.FP++;
            return 'X';
        }
    } else {
        // Do not count if the rank of target is higher than current rank
        TaxID targetTaxIdAtRank = ncbiTaxonomy.getTaxIdAtRank(target, rank);
        // cout << targetTaxIdAtRank << endl;
        const TaxonNode * targetNode = ncbiTaxonomy.taxonNode(targetTaxIdAtRank);
        int rankIdx = ncbiTaxonomy.findRankIndex2(rank);
        // cout << shot << " " << targetTaxIdAtRank << " " << targetNode->rankIdx << " " << endl;
        if (ncbiTaxonomy.findRankIndex2(ncbiTaxonomy.getString(targetNode->rankIdx)) > rankIdx) {
            return '-';
        }
        
        // False negative; no classification or meaningless classification
        if(shot == 1 || shot == 0) {
            count.FN ++;
            count.total ++;
            return 'N';
        }

        // False negative if the rank of shot is higher than current rank
        TaxID shotTaxIdAtRank = ncbiTaxonomy.getTaxIdAtRank(shot, rank);
        const TaxonNode * shotNode = ncbiTaxonomy.taxonNode(shotTaxIdAtRank);
        if (ncbiTaxonomy.findRankIndex2(ncbiTaxonomy.getString(shotNode->rankIdx)) > rankIdx) {
            count.FN ++;
            count.total ++;
            return 'N';
        }   
        count.total++;
        if(shotTaxIdAtRank == targetTaxIdAtRank){
            count.TP++;
            return 'O';
        } else {
            count.FP++;
            return 'X';
        }
    }
}

char compareTaxonAtRank_CAMI_euk(TaxID shot, TaxID target, TaxonomyWrapper & ncbiTaxonomy, CountAtRank & count,
                             const string & rank) {
    // Do not count if the rank of target is higher than current rank
    TaxID targetTaxIdAtRank = ncbiTaxonomy.getTaxIdAtRank(target, rank);
    const TaxonNode * targetNode = ncbiTaxonomy.taxonNode(targetTaxIdAtRank);
    int rankIdx = NcbiTaxonomy::findRankIndex(rank);
    if (NcbiTaxonomy::findRankIndex(ncbiTaxonomy.getString(targetNode->rankIdx)) > rankIdx) {
        return '-';
    }

    // Do not count if target is not eukaryote
    if (ncbiTaxonomy.getTaxIdAtRank(target, "superkingdom") != 2759) {
        return '-';
    }

    // False negative; no classification or meaningless classification
    if(shot == 1 || shot == 0) {
        count.FN ++;
        count.total ++;
        return 'N';
    }

    // False negative if the rank of shot is higher than current rank
    TaxID shotTaxIdAtRank = ncbiTaxonomy.getTaxIdAtRank(shot, rank);
    const TaxonNode * shotNode = ncbiTaxonomy.taxonNode(shotTaxIdAtRank);
    if (NcbiTaxonomy::findRankIndex(ncbiTaxonomy.getString(shotNode->rankIdx)) > rankIdx) {
        count.FN ++;
        count.total ++;
        return 'N';
    }

    count.total++;
    if(shotTaxIdAtRank == targetTaxIdAtRank){
        count.TP++;
        return 'O';
    } else {
        count.FP++;
        return 'X';
    }
}

char compareTaxon_overclassification(TaxID shot, TaxID target, TaxonomyWrapper & ncbiTaxonomy, CountAtRank & count,
                                     const string & rank){
    // Do not count if the rank of target is higher than current rank
//    TaxID targetTaxIdAtRank = ncbiTaxonomy.getTaxIdAtRank(target, rank);
    const TaxonNode * targetNode = ncbiTaxonomy.taxonNode(target);
    int rankIdx = NcbiTaxonomy::findRankIndex(rank);
    if (NcbiTaxonomy::findRankIndex(ncbiTaxonomy.getString(targetNode->rankIdx)) > rankIdx) {
        return '-';
    }


    // False negative; no classification or meaningless classification
    if(shot == 1 || shot == 0) {
        count.FN ++;
        count.total ++;
        return 'N';
    }

    // False negative if the rank of shot is higher than current rank
    const TaxonNode * shotNode = ncbiTaxonomy.taxonNode(shot);
    if (NcbiTaxonomy::findRankIndex(ncbiTaxonomy.getString(shotNode->rankIdx)) > rankIdx) {
        count.FN ++;
        count.total ++;
        return 'N';
    }

    count.total++;
    if(shot == target){
        count.TP++;
        return 'O';
    } else {
        count.FP++;
        return 'X';
    }
}

// TP: HIV-1 at species rank
// FP: Classifications to other taxa
// FN: Not-classified
char compareTaxon_hivExclusion(TaxID shot, TaxID target, CountAtRank & count){
    // False negative; no classification or meaningless classification
    if(shot == 1 || shot == 0) {
        count.FN ++;
        count.total ++;
        return 'N';
    }
    count.total++;
    if(shot == target){
        count.TP++;
        return 'O';
    } else {
        count.FP++;
        return 'X';
    }
}
