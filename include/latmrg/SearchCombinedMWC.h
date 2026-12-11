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

#ifndef LATMRG_SEARCHCOMBINEDMWC_H
#define LATMRG_SEARCHCOMBINEDMWC_H

#include <cstdint>
#include <stdexcept>
#include <memory>
#include <vector>
#include <cmath>

#include "latmrg/SearchBase.h"
#include "latmrg/LCGLattice.h"
#include "latmrg/MWCComponent.h"

namespace LatMRG {

template<typename Int, typename Real>
struct SearchCombinedMWC : public SearchBase<Int, Real, LCGLattice<Int, Real>>
{
    SearchCombinedMWC() : SearchBase<Int, Real, LCGLattice<Int, Real>>(COMBO) {this->numComp = 0; this->order = 1; this->componentGenType = MWC; }

    template<typename SearchType> int performSearch(void (SearchType::*searchLoop)(IntLattice<Int, Real>*, int&))
    {
        this->modulus = Int(2); // Temporary value for base-class setup.
        workingLattice.reset();
        return SearchBase<Int, Real, LCGLattice<Int, Real>>::template performSearch<SearchType>(searchLoop);
    }
 
    /**
     * Input lists of MWC candidates, one list per component.
     * Each candidate stores its MWC base, its coefficients a_0,...,a_k,
     * and its associated LCG modulus.
     */
    std::vector<CandidateList<Int>> components;

    /**
    * Parameters of the currently selected combination. The component
    * moduli may change when another candidate is selected from a list.
    */
    std::vector<Int> currentComponentModuli;
    std::vector<IntVec> currentComponentCoefficients;
    std::vector<Int> currentComponentBases;

    // Number of candidates per component considered by random sampling.
    int64_t numSelectedPerComponent = 1000;
    int64_t getNumSelectedPerComponent() const {return numSelectedPerComponent;}
    void setNumSelectedPerComponent(int64_t value) {numSelectedPerComponent = value;}

    void addComponentCandidates(const CandidateList<Int>& candidates);
    void clearComponents();
    void removeComponent(int64_t index);
    
    // Also orders must be handled correctly in this case
    void setGenFileReader(GenFileReader<Int>& reader)
    {
        if (reader.getNumComponents() < 2) throw std::invalid_argument("SearchCombinedMWC requires at least two components");
        this->genFileReader = &reader;
        this->numComp = static_cast<long>(reader.getNumComponents());
    }

    /**
     * Returns the associated LCG modulus of the currently selected
     * candidate for component i—not a fixed modulus for its input list.
     */
    Int getComponentModulus(int i) const override {return currentComponentModuli.at(i);}
    long getComponentOrder(int i) const override {
        if (this->genFileReader) return this->genFileReader->getComponentOrder(i);
        return components.at(i).getOrder();
    }
    Int getComponentBase(int i) const override
    {
        if (this->genFileReader) return this->genFileReader->getComponentBase(i);
        return components.at(i).getList().front().getBase();
    }
    const IntVec& getCurrentCoefficients() const override {return this->aa;}

     /**
     * Search strategies. Each function generates and tests candidate coefficient
     * vectors until its search region or a configured limit is reached.
     * searchLoopDeterministic calculates all combinations of the stored list of candidates.
     * SearchLoopRandom draws random combinations of the stored lists of candidates.
     * * SearchLoopFromFile checks all generators stored in a .gen file
     */
    void searchLoopDeterministic(IntLattice<Int, Real>* proj, int& old);
    void searchLoopRandom(IntLattice<Int, Real>* proj, int& old);
    void searchLoopFromFile(IntLattice<Int, Real>* proj, int& old);

    /**
    * Computes the associated combined LCG for one selection of MWC
    * candidates. Sets this->modulus to the product of their associated
    * LCG moduli and this->aa[1] to the combined multiplier.
    * Also records the selected component parameters above.
    *
    * Returns false if the selected moduli are not pairwise coprime.
    */
    bool computeCombination(const IntVec& selectedCandidates);

    /**
    * Updates the modulus-dependent state for the current combined candidate:
    * modular arithmetic, the projection lattice, and the FOM normalizer.
    * Unlike in SearchMWC, this function does not compute or validate the 
    * modulus, because computeCombination has already done that.
     */
    void prepareCandidate(IntLattice<Int, Real>* proj);

    /**
     * Checks the period requirement for the current selection of
     * components. The precise combined-period rule is still to be added.
     */
    bool checkMaxPeriod(LCGLattice<Int, Real>& lat) override;

    /**
    * Weights in the combination of component outputs.
    * Currently every component is fixed at 1 by addComponentCandidates().
    */
    std::vector<Int> delta;

    /**
    * Object for creating a LCG lattice
    */
    std::unique_ptr<LCGLattice<Int, Real>> workingLattice;

    // Returns the current combined lattice
    LCGLattice<Int, Real>& getWorkingLattice() override;
};


//============================================================================
// Implementation

template<typename Int, typename Real>
bool SearchCombinedMWC<Int, Real>::computeCombination(const IntVec& selectedCandidates)
{
    std::vector<Int> selectedModuli;
    std::vector<Int> selectedBases;
    std::vector<IntVec> selectedCoefficients;
    Int index, m, otherModuli, inverse, weight;
    selectedModuli.reserve(components.size());
    selectedBases.reserve(components.size());
    selectedCoefficients.reserve(components.size());
    // Select one MWC candidate from each component list.
    for (std::size_t c = 0; c < components.size(); ++c) {
        const auto& list = components[c].getList();
        index = selectedCandidates[c];
        auto it = list.begin();
        for (Int n(0); n < index && it != list.end(); ++n) ++it;
        if (it == list.end()) throw std::out_of_range("Candidate index is out of range");
        const Candidate<Int>& candidate = *it;
        m = candidate.getModulus();
        // CRT requires the selected moduli—not merely the lists—to be
        // pairwise coprime.
        for (const Int& previous : selectedModuli) {
            if (NTL::GCD(m, previous) != Int(1)) return false;
        }
        selectedModuli.push_back(m);
        selectedBases.push_back(candidate.getBase());
        selectedCoefficients.push_back(candidate.getAa());
    }
    Int product(1);
    for (const Int& n : selectedModuli) product *= n;
    // The associated combined LCG multiplier A satisfies
    // A = b_c (mod m_c) for every selected component c.
    Int multiplier(0);
    for (std::size_t c = 0; c < selectedModuli.size(); ++c) {
        m = selectedModuli[c];
        otherModuli = product / m;
        inverse = NTL::InvMod(otherModuli % m, m);
        weight = otherModuli * inverse;
        multiplier = (multiplier + selectedBases[c] * weight) % product;
    }
    this->modulus = product;
    this->aa.SetLength(2); // Associated combined LCG has order 1.
    this->aa[0] = Int(0);
    this->aa[1] = multiplier;
    currentComponentModuli = std::move(selectedModuli);
    currentComponentCoefficients = std::move(selectedCoefficients);
    currentComponentBases = std::move(selectedBases);
    return true;
}

//============================================================================

/**
 * Tests combined MWCs stored in a .gen file. Component periods are
 * assumed to have been checked before the file was created.
 */
template<typename Int, typename Real>
void SearchCombinedMWC<Int, Real>::searchLoopFromFile(IntLattice<Int, Real>* proj, int& old)
{
    if (!this->genFileReader) throw std::logic_error("No .gen reader configured");
    std::vector<IntVec> componentCoefficients;
    Int product, multiplier, m, otherModuli, inverse, weight;
    unsigned iterationsUntilTimeCheck = 0;
    while (this->numCandidatesExamined < this->maxNumGen) {
        if (this->timeExpired(iterationsUntilTimeCheck)) break;
        if (!this->genFileReader->readNext(componentCoefficients)) break;
        ++this->numCandidatesExamined;
        std::vector<Int> componentModuli;
        std::vector<Int> componentBases;
        componentModuli.reserve(this->numComp);
        componentBases.reserve(this->numComp);
        product = 1;
        bool accepted = true;
        for (long c = 0; c < this->numComp; ++c) {
            const Int b = this->genFileReader->getComponentBase(c);
            const IntVec& coefficients = componentCoefficients[c];
            if (NTL::GCD(coefficients[0], b) != Int(1)) {
                accepted = false;
                break;
            }
            const Int m = computeLCGModulusMWC(b, coefficients);
            for (const Int& previous : componentModuli) {
                if (NTL::GCD(m, previous) != Int(1)) {
                    accepted = false;
                    break;
                }
            }
            if (!accepted) break;
            componentModuli.push_back(m);
            componentBases.push_back(b);
            product *= m;
        }
        if (accepted) {
            multiplier = 0;
            for (long c = 0; c < this->numComp; ++c) {
                m = componentModuli[c];
                otherModuli = product / m;
                inverse = NTL::InvMod(otherModuli % m, m);
                weight = otherModuli * inverse;
                multiplier = (multiplier + componentBases[c] * weight) % product;
            }
            this->modulus = product;
            this->aa.SetLength(2);
            this->aa[0] = Int(0);
            this->aa[1] = multiplier;
            currentComponentModuli = componentModuli;
            prepareCandidate(proj);
            if (this->maxPeriod) ++this->numMaxPeriodCandidates;
            this->testCandidate(proj, &componentCoefficients, nullptr, &componentBases);
            if (!this->calculateFOM && this->bestCandidates.full()) break;
        }
        if (this->progress) old = this->printProgress(old);
    }
}

//============================================================================

/**
* Updates the modulus-dependent state for the current combined candidate:
* modular arithmetic, the projection lattice, and the FOM normalizer.
*/
template<typename Int, typename Real> void SearchCombinedMWC<Int, Real>::prepareCandidate(IntLattice<Int, Real>* proj)
{
    // computeCombination() has already set the current combined modulus.
    setModulusIntP<Int>(this->modulus);
    if (this->calculateFOM) {
        proj->setModulus(this->modulus);
        if (this->dualLattice) this->fom->getNormalizer()->computeBounds(-log(this->modulus), 1);
        else this->fom->getNormalizer()->computeBounds(log(this->modulus), 1);
    }
}

//============================================================================

/**
 * Tests combinations of the candidate lists supplied for the components.
 *
 * Enumerates the Cartesian product of the lists, selecting one candidate
 * from each component. For every selection, computes the combined
 * coefficient vector, evaluates its figure of merit, and retains it if
 * it ranks among the best combined generators.
 *
 * Assumes the supplied lists contain full-period component candidates;
 * it does not search for components or recheck their periods.
 */
template<typename Int, typename Real>
void SearchCombinedMWC<Int, Real>::searchLoopDeterministic(IntLattice<Int, Real>* proj, int& old)
{
    if (components.empty()) throw std::invalid_argument("No MWC components configured");
    std::vector<std::size_t> positions(components.size(), 0);
    IntVec selectedCandidates;
    int64_t validCombinations = 0;
    selectedCandidates.SetLength(static_cast<long>(components.size()));
    unsigned iterationsUntilTimeCheck = 0;
    while (this->numCandidatesExamined < this->maxNumGen) {
        if (this->timeExpired(iterationsUntilTimeCheck)) break;
        for (std::size_t c = 0; c < components.size(); ++c) {
            selectedCandidates[c] =  NTL::conv<Int>(static_cast<long>(positions[c]));
        }
        ++this->numCandidatesExamined;
        if (computeCombination(selectedCandidates)) {
            ++validCombinations;
            prepareCandidate(proj);
            // The input lists are assumed to contain candidates that
            // satisfied the requested component-period condition.
            if (this->maxPeriod) ++this->numMaxPeriodCandidates;
            this->testCandidate(proj, &currentComponentCoefficients, nullptr, &currentComponentBases);
            if (!this->calculateFOM && this->bestCandidates.full()) break;
        }
        if (this->progress) old = this->printProgress(old);
        // Advance to the next selection; the last component varies fastest.
        std::size_t c = components.size();
        while (c > 0) {
            --c;
            if (++positions[c] < components[c].getList().size()) break;
            positions[c] = 0;
        }
        if (c == 0 && positions[0] == 0)  break; // All combinations have been examined.
    }
    if (validCombinations == 0) throw std::runtime_error("No valid combined MWC candidate was tested");
}

//============================================================================

/**
 * Randomly tests combinations of the supplied component candidate lists.
 *
 * On each iteration, draws one candidate from each component list,
 * computes the combined coefficient vector, evaluates its figure of merit,
 * and retains it if it ranks among the best combined generators. Draws are 
 * made with replacement, so a combination may be tested more than once. 
 *
 * Assumes the supplied lists already contain full-period components;
 * it does not generate or rank component candidates.
 */
template<typename Int, typename Real>
void SearchCombinedMWC<Int, Real>::searchLoopRandom(IntLattice<Int, Real>* proj, int& old)
{
    IntVec selectedCandidates;
    int64_t validCombinations = 0;
    selectedCandidates.SetLength(static_cast<long>(components.size()));
    unsigned iterationsUntilTimeCheck = 0;
    while (this->numCandidatesExamined < this->maxNumGen) {
        if (this->timeExpired(iterationsUntilTimeCheck)) break;
        // Draw one candidate from each component list.
        for (std::size_t c = 0; c < components.size(); ++c) {
            selectedCandidates[c] = randInt(0, components[c].getList().size() - 1);
        }
        ++this->numCandidatesExamined;
        if (computeCombination(selectedCandidates)) {
            ++validCombinations;
            prepareCandidate(proj);
            // The input lists are assumed to contain candidates that
            // satisfy the desired component-period requirement.
            if (this->maxPeriod) ++this->numMaxPeriodCandidates;
            this->testCandidate(proj, &currentComponentCoefficients, nullptr, &currentComponentBases);
            if (!this->calculateFOM && this->bestCandidates.full()) break;
        }
        if (this->progress) old = this->printProgress(old);
    }
    if (validCombinations == 0) throw std::runtime_error("No valid combined MWC candidate was tested");
}

//============================================================================

template<typename Int, typename Real>
void SearchCombinedMWC<Int, Real>::addComponentCandidates(const CandidateList<Int>& candidates)
{
    const auto& list = candidates.getList();
    if (list.empty()) throw std::invalid_argument("Cannot add an empty candidate list");

    const Int& componentBase = list.front().getBase();
    const long componentOrder = list.front().getOrder();

    for (const Candidate<Int>& candidate : list) {
        if (candidate.getBase() != componentBase || candidate.getOrder() != componentOrder)
            throw std::invalid_argument("Candidates in one MWC component must have the same base and order");
    }
    components.push_back(candidates);
    delta.push_back(Int(1));
    this->numComp = static_cast<long>(components.size());
    // The combined modulus depends on the candidates selected later.
    this->modulus = Int(0);
    currentComponentModuli.clear();
    currentComponentCoefficients.clear();
    workingLattice.reset();
}

//============================================================================

template<typename Int, typename Real>
void SearchCombinedMWC<Int, Real>::clearComponents()
{
    components.clear();
    delta.clear();
    this->numComp = 0;
    this->modulus = Int(0);
    currentComponentModuli.clear();
    currentComponentCoefficients.clear();
    workingLattice.reset();
}

//============================================================================

template<typename Int, typename Real>
void SearchCombinedMWC<Int, Real>::removeComponent(int64_t index)
{
    components.erase(components.begin() + index);
    delta.erase(delta.begin() + index);
    this->numComp = static_cast<long>(components.size());
    this->modulus = Int(0);
    currentComponentModuli.clear();
    currentComponentCoefficients.clear();
    workingLattice.reset();
}

//===========================================================================

/**
 * Returns the working lattice for the current candidate.
 *
 * Constructs the lattice on first use and updates it with the current
 * coefficients on subsequent calls. This function is called only when
 * computing a figure of merit, so period-only searches do not construct
 * a lattice.
 */
template<typename Int, typename Real>
LCGLattice<Int, Real>& SearchCombinedMWC<Int, Real>::getWorkingLattice()
{
    if (!workingLattice) {workingLattice = std::make_unique<LCGLattice<Int, Real>>(this->maxdim, this->norm);}
    workingLattice->setModulus(this->modulus);
    workingLattice->seta(this->aa[1]);
    return *workingLattice;
}

//===========================================================================

/**
* Checking is not supported for combined MWCs
* Probably this function will not be used since it requires to pass a lattice object which has not been creater.
* Delete it if it is not necessary.
*/
template<typename Int, typename Real>
bool SearchCombinedMWC<Int, Real>::checkMaxPeriod(LCGLattice<Int, Real>&)
{
    throw std::logic_error("Combined MWC period checking is not implemented; ""component candidates must be period-checked before adding them");
}

} // namespace LatMRG

#endif // LATMRG_SEARCHCOMBINEDMWC_H