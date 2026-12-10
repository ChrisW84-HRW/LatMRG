/**
 * Demonstrates several searches for simple and combined MWCs.
 *
 * The simple searches test random, exhaustive, and power-of-two
 * coefficient generation for MWCs of orders 1 and 2. They retain
 * candidates satisfying the half-period requirement and rank them 
 * by a figure of merit based of the dual lattice.
 *
 * The combined search first collects period-qualified components
 * without calculating their figures of merit. It then evaluates
 * combinations of those components, retains the best results, and
 * independently checks their CRT parameters and figures of merit.
 *
 */
#define TYPES_CODE ZD     // Int = ZZ, Real = double

#include <cmath>
#include <cstdint>
#include <ctime>
#include <iostream>
#include <string>
#include <vector>

#include <NTL/ZZ.h>

#include "latmrg/IntFactorization.h"
#include "latmrg/SearchMWC.h"
#include "latmrg/SearchCombinedMWC.h"

using namespace LatMRG;

namespace {

int64_t maxdim = 12;
int numMult = 1000000;

using SearchLoop = void (SearchMWC<Int, Real>::*)(IntLattice<Int, Real>*, int&);

void runExample(const std::string& title, long order, int64_t exponent, const IntVec& low, const IntVec& high, const NTL::Vec<int64_t>& t,
    SearchLoop loop, int numBestGen, const std::vector<int>& equalityGroups = {}, const std::vector<long>& numPowerTwo = {}, const std::vector<long>& maxPowerTwo = {})
{
    ReducerBB<Int, Real> red(maxdim);
    red.maxNodesBB = 1000000;

    WeightsUniform weights(1.0);

    // prepareCandidate() updates these bounds for each candidate modulus.
    NormaBestLat norma(-2, 1, maxdim);
    FigureOfMeritDualM<Int, Real> fom(t, weights, norma, &red, true);
    fom.setLowBound(0.0);

    SearchMWC<Int, Real> search;
    search.setOrder(order);
    search.setExponent(exponent);
    search.setLowBoundaries(low);
    search.setHighBoundaries(high);
    search.setEqualityGroups(equalityGroups);

    if (!numPowerTwo.empty()) {
        search.setNumPowerTwo(numPowerTwo);
        search.setMaxPowerTwo(maxPowerTwo);
    }

    search.setPeriodRequirement(PeriodRequirement::SafePrimeHalfPeriod);
    search.setMaxDim(maxdim);
    search.setFOM(fom);
    search.setDualLattice(true);
    search.setCalculateFOM(true);
    search.setMaxPeriod(true);
    search.setBestFOM(true);
    search.setNumBestGen(numBestGen);
    search.setMaxNumGen(numMult);
    search.setTimeLimit(7200.0);
    search.setProgress(true);
    search.setVerbose(0);

    std::cout << "\n #######################################"
              << "\n " << title
              << "\n #######################################\n";

    const std::clock_t start = std::clock();
    search.performSearch(loop);
    const std::clock_t end = std::clock();

    std::cout << "\nCPU time: "
              << static_cast<double>(end - start) / CLOCKS_PER_SEC
              << " seconds\n"
              << "Vectors examined: "
              << search.numCandidatesExamined << '\n'
              << "Safe-prime candidates: "
              << search.numMaxPeriodCandidates << '\n';

    int rank = 0;
    for (const Candidate<Int>& candidate :
         search.bestCandidates.getList()) {
        std::cout << ++rank
                  << ". FOM = " << candidate.getMerit()
                  << ", m = " << candidate.getModulus()
                  << ", aa = " << candidate.getAa() << '\n';
    }
}

} // namespace

int main()
{
    // Original order-1 example.
    NTL::Vec<int64_t> t1;
    t1.SetLength(5);
    t1[0] = 12;
    t1[1] = 12;
    t1[2] = 10;
    t1[3] = 10;
    t1[4] = 8;

    IntVec low1, high1;
    int64_t power1 = 64;
    low1.SetLength(2);
    high1.SetLength(2);
    low1[0] = high1[0] = Int(-1);
    low1[1] = power(Int(2), power1) * 9 / 10;
    high1[1] = NTL::power(Int(2), power1) - 1;

    runExample("Random MWCs of order 1 with a_0 = -1", 1, power1, low1, high1, t1, &SearchMWC<Int, Real>::searchLoopRandom, 1);

    // Original order-2 example: a_1 = 0; draw a_2.
    NTL::Vec<int64_t> t2 = t1;
    t2[1] = 0;

    IntVec low2, high2;
    low2.SetLength(3);
    high2.SetLength(3);
    low2[0] = high2[0] = Int(-1);
    low2[1] = high2[1] = Int(0);
    low2[2] = power(Int(2), power1) * 9 / 10;
    high2[2] = NTL::power(Int(2), power1) - 1;

    runExample("Random MWCs of order 2 with a_0 = -1 and a_1 = 0", 2, power1, low2, high2, t2, &SearchMWC<Int, Real>::searchLoopRandom, 1);

    // a) Random search with a_1 = a_2 and a_0 = -1.
    IntVec lowA, highA;
    int64_t power2 = 16;
    lowA.SetLength(3);
    highA.SetLength(3);
    lowA[0] = highA[0] = Int(-1);
    lowA[1] = lowA[2] =  power(Int(2), power2) * 9 / 10;
    highA[1] = highA[2] = NTL::power(Int(2), power2) - 1;

    runExample("Random MWCs of order 2 with a_0 = -1 and a_1 = a_2", 2, power2, lowA, highA, t2, &SearchMWC<Int, Real>::searchLoopRandom, 3, {1, 1});

    // b) Exhaustive search: 1000 choices of a_1 times
    //    1000 choices of a_2, with a_0 = -1.
    IntVec lowB, highB;
    lowB.SetLength(3);
    highB.SetLength(3);
    lowB[0] = highB[0] = Int(-1);
    lowB[1] = Int(0);
    highB[1] = Int(999);
    lowB[2] = NTL::power(Int(2), power2) - 1000;
    highB[2] = NTL::power(Int(2), power2) - 1;
    runExample("Exhaustive MWCs of order 2: 1000 x 1000, a_0 = -1", 2, power2, lowB, highB, t2, &SearchMWC<Int, Real>::searchLoopExhaustive, 3);

    // c) Random signed sums of powers of two.
    IntVec lowC, highC;
    lowC.SetLength(3);
    highC.SetLength(3);
    lowC[0] = highC[0] = Int(-1);
    lowC[1] = Int(-1023);
    highC[1] = Int(1023);
    lowC[2] = NTL::power(Int(2), power2) * 9 / 10;
    highC[2] = NTL::power(Int(2), power2) - 1;

    runExample("Random power-of-two MWCs of order 2 with a_0 = -1", 2, power2, lowC, highC, t2, &SearchMWC<Int, Real>::searchLoopRandomPowerOfTwo, 3, {}, {1, 3, 3}, {0, 18, 18});

    std::cout << "\n #######################################"
              << "\n Deterministic combined MWC test"
              << "\n #######################################\n";

    // First stage: collect period-qualified components without computing FOMs.
    IntVec lowFirst, highFirst, lowSecond, highSecond;
    lowFirst.SetLength(2);
    highFirst.SetLength(2);
    lowSecond.SetLength(2);
    highSecond.SetLength(2);

    int64_t power3 = 20;
    lowFirst[0] = highFirst[0] = Int(-1);
    lowFirst[1] = NTL::power(Int(2), power3) - 2000;
    highFirst[1] = NTL::power(Int(2), power3) - 1;

    int64_t power4 = 22;
    lowSecond[0] = highSecond[0] = Int(-1);
    lowSecond[1] = NTL::power(Int(2), power4) - 2000;
    highSecond[1] = NTL::power(Int(2), power4) - 1;

    SearchMWC<Int, Real> first;
    first.setOrder(1);
    first.setExponent(power3); // b_1 = 2^20
    first.setLowBoundaries(lowFirst);
    first.setHighBoundaries(highFirst);
    first.setPeriodRequirement(PeriodRequirement::SafePrimeHalfPeriod);
    first.setMaxPeriod(true);
    first.setCalculateFOM(false);
    first.setNumBestGen(2000);
    first.setMaxNumGen(2000);
    first.setProgress(false);
    first.setVerbose(0);
    first.performSearch(&SearchMWC<Int, Real>::searchLoopExhaustive);

    SearchMWC<Int, Real> second;
    second.setOrder(1);
    second.setExponent(power4); // b_2 = 2^22
    second.setLowBoundaries(lowSecond);
    second.setHighBoundaries(highSecond);
    second.setPeriodRequirement(PeriodRequirement::SafePrimeHalfPeriod);
    second.setMaxPeriod(true);
    second.setCalculateFOM(false);
    second.setNumBestGen(2000);
    second.setMaxNumGen(2000);
    second.setProgress(false);
    second.setVerbose(0);
    second.performSearch(&SearchMWC<Int, Real>::searchLoopExhaustive);

    std::cout << "Component candidates: "
              << first.bestCandidates.getList().size() << " and "
              << second.bestCandidates.getList().size() << '\n';

    if (first.bestCandidates.getList().empty() || second.bestCandidates.getList().empty())
        throw std::runtime_error("No MWC component candidates found");

    // Second stage: evaluate all combinations.
    ReducerBB<Int, Real> combinedRed(maxdim);
    combinedRed.maxNodesBB = 1000000;
    WeightsUniform combinedWeights(1.0);

    // prepareCandidate() replaces these initial bounds for each combination.
    NormaBestLat combinedNorma(-std::log(2.0), 1, maxdim);
    FigureOfMeritDualM<Int, Real> combinedFom(t2, combinedWeights, combinedNorma, &combinedRed, true);
    combinedFom.setLowBound(0.0);

    const std::size_t expectedSelections = first.bestCandidates.getList().size() * second.bestCandidates.getList().size();
    

    SearchCombinedMWC<Int, Real> combined;
    combined.addComponentCandidates(first.bestCandidates);
    combined.addComponentCandidates(second.bestCandidates);
    combined.setMaxDim(maxdim);
    combined.setFOM(combinedFom);
    combined.setDualLattice(true);
    combined.setCalculateFOM(true);
    combined.setMaxPeriod(true); // Trust the period-filtered input lists.
    combined.setBestFOM(true);
    combined.setNumBestGen(10); // Keep 10 valid combinations in this test.
    combined.setMaxNumGen(static_cast<int>(expectedSelections));
    combined.setTimeLimit(7200.0);
    combined.setProgress(false);
    combined.setVerbose(0);
    combined.setOutputToGenFile(false);

    const std::clock_t combinedStart = std::clock();
    combined.performSearch(&SearchCombinedMWC<Int, Real>::searchLoopDeterministic);
    const std::clock_t combinedEnd = std::clock();

    std::cout << "Combinations examined: "
              << combined.numCandidatesExamined
              << "\nValid combinations: "
              << combined.numMaxPeriodCandidates
              << "\nCPU time: "
              << static_cast<double>(combinedEnd - combinedStart) /
                     CLOCKS_PER_SEC
              << " seconds\n";

    // Independently verify the CRT data and FOM of each retained result.
    ReducerBB<Int, Real> checkRed(maxdim);
    checkRed.maxNodesBB = 1000000;
    WeightsUniform checkWeights(1.0);
    NormaBestLat checkNorma(-log(2.0), 1, maxdim);
    FigureOfMeritDualM<Int, Real> checkFom(t2, checkWeights, checkNorma, &checkRed, true);
    checkFom.setLowBound(0.0);

    int rank = 0;
    for (const Candidate<Int>& candidate :
         combined.bestCandidates.getList()) {
        const auto& coefficients = candidate.getComponentCoefficients();
        const auto& bases = candidate.getComponentBases();
        if (coefficients.size() != 2 || bases.size() != 2)
            throw std::runtime_error("Retained component data is incomplete");
        const Int m0 = computeLCGModulusMWC(bases[0], coefficients[0]);
        const Int m1 = computeLCGModulusMWC(bases[1], coefficients[1]);
        if (candidate.getModulus() != m0 * m1 || candidate.getAa()[1] % m0 != bases[0] % m0 || candidate.getAa()[1] % m1 != bases[1] % m1)
            throw std::runtime_error("Combined CRT parameters are incorrect");
        checkNorma.computeBounds(-log(candidate.getModulus()), 1);
        LCGLattice<Int, Real> lattice(candidate.getModulus(), maxdim);
        lattice.seta(candidate.getAa()[1]);
        IntLattice<Int, Real> projection(candidate.getModulus(), t2.length(), L2NORM);
        const double checkedMerit = checkFom.computeMerit(lattice, projection);
        if (std::abs(checkedMerit - candidate.getMerit()) > 1e-10)
            throw std::runtime_error("Combined FOM does not match");
        std::cout << ++rank
                  << ". FOM = " << candidate.getMerit()
                  << ", m = " << candidate.getModulus()
                  << ", mulitplier of associated LCG = " << candidate.getAa()[1] << '\n'
                  << "   component 1: b = " << bases[0]
                  << ", aa = " << coefficients[0] << '\n'
                  << "   component 2: b = " << bases[1]
                  << ", aa = " << coefficients[1] << '\n';
    }
    return 0;
}