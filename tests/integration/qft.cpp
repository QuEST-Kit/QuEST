/** @file
 * Integration tests of the Quantum Fourier Transform upon Quregs
 * which are too large to validate via serial replication (like the
 * unit tests perform), comparing instead against the canonical
 * circuit of Hadamards, controlled-phase gates and SWAPs, which the
 * QFT routine merges into fewer, bespoke operations.
 *
 * @author KainanP
 */

#include "quest.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "tests/utils/macros.hpp"
#include "tests/utils/cache.hpp"
#include "tests/utils/compare.hpp"
#include "tests/utils/random.hpp"

#include <algorithm>
#include <string>
#include <vector>
#include <cmath>

using std::vector;
using namespace Catch::Matchers;


#define TEST_TAG \
    LABEL_INTEGRATION_TAG



void applyCanonicalQftCircuit(Qureg qureg, vector<int> targs, bool inverse) {

    int n = targs.size();
    qreal pi = 3.14159265358979323846;

    if (inverse) {
        for (int k=0; k<n/2; k++)
            applySwap(qureg, targs[k], targs[n-1-k]);

        for (int k=0; k<n; k++) {
            for (int m=0; m<k; m++)
                applyTwoQubitPhaseShift(qureg, targs[k], targs[k-m-1], - pi / std::pow(2., m+1));
            applyHadamard(qureg, targs[k]);
        }

    } else {
        for (int k=n-1; k>=0; k--) {
            applyHadamard(qureg, targs[k]);
            for (int m=0; m<k; m++)
                applyTwoQubitPhaseShift(qureg, targs[k], targs[k-m-1], pi / std::pow(2., m+1));
        }

        for (int k=0; k<n/2; k++)
            applySwap(qureg, targs[k], targs[n-1-k]);
    }
}


void testQftAgreesWithCanonicalCircuit(Qureg qureg, Qureg other, Qureg pure) {

    qreal eps = std::max({(qreal) 1E-5, getTestAbsoluteEpsilon()});

    // include the full-state QFT and the QFT upon random, unordered subsets of
    // qubits, which can span both the suffix and (when distributed) prefix
    int numReps = 5;
    for (int r=0; r<numReps; r++) {

        int numTargs = (r == 0)? qureg.numQubits : getRandomInt(1, qureg.numQubits+1);
        auto targs = getRandomSubRange(0, qureg.numQubits, numTargs);
        bool inverse = r % 2;

        // other = |pure> or |pure><pure|
        initRandomPureState(pure);
        if (qureg.isDensityMatrix) {
            initPureState(qureg, pure);
            initPureState(other, pure);
        } else {
            setQuregToClone(qureg, pure);
            setQuregToClone(other, pure);
        }

        applyQuantumFourierTransform(qureg, targs.data(), targs.size(), inverse);
        applyCanonicalQftCircuit(other, targs, inverse);

        // the outputs agree only if their distance is zero, or their overlap one
        CAPTURE( targs, inverse );
        if (qureg.isDensityMatrix)
            REQUIRE_THAT( calcDistance(qureg, other), WithinAbs(0, eps) );
        else
            REQUIRE_THAT( std::real(calcInnerProduct(qureg, other)), WithinAbs(1, eps) );
    }
}


/// @ingroup integrationtests
TEST_CASE( "quantum fourier transform", TEST_TAG ) {

    for (auto [deploy, useMPI, useGPU, useOMP] : getSupportedDeployments()) {
        for (int isDensMatr : {0, 1}) {

            // Qureg size determined by deployment, and large enough that the targets
            // span many chunks of the backend's precomputed phase tables
            int numQubits = (isDensMatr)? 6 : 12;
            if (useMPI || useOMP || useGPU)
                numQubits = (isDensMatr)? 10 : 18;

            auto label = (
                deploy + ", " + (isDensMatr? "density matrix" : "statevector") +
                ", qubits = " + std::to_string(numQubits));

            DYNAMIC_SECTION( label ) {

                Qureg qureg = createCustomQureg(numQubits, isDensMatr, useMPI, useGPU, useOMP);
                Qureg other = createCustomQureg(numQubits, isDensMatr, useMPI, useGPU, useOMP);
                Qureg pure  = createCustomQureg(numQubits, 0,          useMPI, useGPU, useOMP);

                testQftAgreesWithCanonicalCircuit(qureg, other, pure);

                destroyQureg(qureg);
                destroyQureg(other);
                destroyQureg(pure);
            }
        }
    }
}
