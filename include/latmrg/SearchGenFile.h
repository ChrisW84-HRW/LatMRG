// This file is part of LatMRG.
//
// Copyright (C) 2012-2026  The LatMRG authors, under the occasional supervision
// of Pierre L'Ecuyer at Universit? de Montr?al.
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
//
//     http://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.

#ifndef LATMRG_SEARCHGENFILE_H
#define LATMRG_SEARCHGENFILE_H

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>

#include "latmrg/GenFileReader.h"
#include "latmrg/SearchMRG.h"
#include "latmrg/SearchCombinedMRG.h"
#include "latmrg/SearchMWC.h"
#include "latmrg/SearchCombinedMWC.h"

namespace LatMRG {

/**
 * Searches generators stored in a .gen file.
 *
 * The caller sets the FOM vector and search options before calling 'run'.
 * The file header ot the .gen file determines whether to use SearchMRG, 
 * SearchCombinedMRG, SearchMWC, or SearchCombinedMWC. 'run' constructs the FOM 
 * and its dependencies, executes searchLoopFromFile from the correct class, 
 * and retains the best candidates for access through 'getBestCandidates'.
 */
template<typename Int, typename Real>
class SearchGenFile
{
public:
    explicit SearchGenFile(const std::string& filename) : reader(filename)  {}

    void setTVector(const NTL::Vec<int64_t>& value) {t = value;}
    void setMaxDim(int64_t value) {maxdim = value;}
    void setNorm(NormType value) {norm = value;}
    void setDualLattice(bool value) {dualLattice = value;}

    void setBestFOM(bool value) {bestFOM = value;}
    void setMaxPeriod(bool value) {maxPeriod = value;}
    void setNumBestGen(int value) {numBestGen = value;}
    void setCalculateFOM(bool value) {calculateFOM = value;}
    void setMaxNumGen(int value) {maxNumGen = value;}

    void setTimeLimit(double value) {timeLimit = value;}
    void setPrintTime(bool value) {printTime = value;}
    void setProgress(bool value) {progress = value; }
    void setOutputToGenFile(bool value) {outputToGenFile = value;}
    void setFilename(const std::string& value) {outputFilename = value;}
    void setVerbose(int value) {verbose = value;}
    void setMaxIterationsUntilTimeCheck(int value) {maxIterationsUntilTimeCheck = value;}

    int run() {
        // For an MRG, the associated lattice modulus is fixed by the
        // header. For an MWC it depends on each candidate, so 2 is only
        // an initial value; the MWC search updates the normalizer.
        Int initialModulus(1);
        long normalizerOrder = 0;
        for (std::size_t c = 0; c < reader.getNumComponents(); ++c) {
            if (reader.getGenType() == MRG) initialModulus *= reader.getComponentModulus(c);
            else if (reader.getGenType() == MWC) initialModulus = Int(2);
            else throw std::invalid_argument("Unsupported generator type in .gen file");
            if (reader.getComponentOrder(c) > normalizerOrder) normalizerOrder = reader.getComponentOrder(c);
        }
        ReducerBB<Int, Real> reducer(maxdim);
        NormaBestLat normalizer(dualLattice ? -log(initialModulus) : log(initialModulus), normalizerOrder, maxdim);
        WeightsUniform weights(1.0);
        FigureOfMeritDualM<Int, Real> fom(t, weights, normalizer, &reducer, true);
        reducer.maxNodesBB = 1000000;
        fom.setLowBound(0.0);
        auto runSearch = [&](auto& search, auto searchLoop) {
            search.setMaxDim(maxdim);
            search.setNorm(norm);
            search.setDualLattice(dualLattice);
            search.setBestFOM(bestFOM);
            search.setMaxPeriod(maxPeriod);
            search.setNumBestGen(numBestGen);
            search.setCalculateFOM(calculateFOM);
            search.setMaxNumGen(maxNumGen);
            search.setTimeLimit(timeLimit);
            search.setPrintTime(printTime);
            search.setProgress(progress);
            search.setOutputToGenFile(outputToGenFile);
            search.setFilename(outputFilename);
            search.setVerbose(verbose);
            search.setMaxIterationsUntilTimeCheck(maxIterationsUntilTimeCheck);
            search.setFOM(fom);
            const int status = search.performSearch(searchLoop);
            bestCandidates = search.bestCandidates;
            return status;
        };

        if (reader.getGenType() == MRG) {
            if (reader.getNumComponents() == 1) {
                SearchMRG<Int, Real> search;
                search.setGenFileReader(reader);
                return runSearch(search, &SearchMRG<Int, Real>::searchLoopFromFile);
            }
            SearchCombinedMRG<Int, Real> search;
            search.setGenFileReader(reader);
            search.calculateModulus();
            return runSearch(search, &SearchCombinedMRG<Int, Real>::searchLoopFromFile);
        }
        if (reader.getGenType() == MWC) {
            if (reader.getNumComponents() == 1) {
                SearchMWC<Int, Real> search;
                search.setGenFileReader(reader);
                return runSearch(search, &SearchMWC<Int, Real>::searchLoopFromFile);
            }
            SearchCombinedMWC<Int, Real> search;
            search.setGenFileReader(reader);
            return runSearch(search, &SearchCombinedMWC<Int, Real>::searchLoopFromFile);
        }
        throw std::invalid_argument("Unsupported generator type in .gen file");
    }
   
    const CandidateList<Int>& getBestCandidates() const {return bestCandidates;}

private:
    GenFileReader<Int> reader;
    NTL::Vec<int64_t> t;
    // Defaults match SearchBase.
    int64_t maxdim = 0;
    NormType norm = L2NORM;
    bool dualLattice = false;
    bool bestFOM = true;
    bool maxPeriod = true;
    int numBestGen = 5; 
    bool calculateFOM = true;
    int maxNumGen = 1000;
    double timeLimit = 600.0;
    bool printTime = true;
    bool progress = false;
    bool outputToGenFile = false;
    std::string outputFilename = "outputSearch.gen";
    int verbose = 1;
    int maxIterationsUntilTimeCheck = 1000;
    CandidateList<Int> bestCandidates{5, true};
};

} // namespace LatMRG

#endif // LATMRG_SEARCHGENFILE_H