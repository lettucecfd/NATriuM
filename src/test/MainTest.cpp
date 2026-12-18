/**
 * @file MainTest.cpp
 * @short 
 * @date 04.09.2013
 * @author Andreas Kraemer, Bonn-Rhein-Sieg University of Applied Sciences, Sankt Augustin
 */

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE Main


#include <boost/test/unit_test.hpp>

#include "natrium/utilities/BasicNames.h"
#include "natrium/utilities/MPIScope.h"

using namespace natrium;

/* MPI has to be initialized before MPI_COMM_WORLD is duplicated
 * That happens quite often in the code, so we have to make sure
 * that MPIInitFinalize has been called before the tests start.
 * This is done by a global fixture:
 */
BOOST_AUTO_TEST_SUITE(Boost_test)


BOOST_GLOBAL_FIXTURE( MPIScope );


// Test if Boost unit test framework is running properly
BOOST_AUTO_TEST_CASE(Boost_test) {
	pout << "Boost_test..." << endl;

	BOOST_CHECK(1 == 1);
	pout << "done" << endl;
}

BOOST_AUTO_TEST_CASE(NestedMPIScopeKeepsRuntimeAlive) {
	const auto outer = MPIGuard::getInstance();
	{
		MPIScope borrowed;
		BOOST_CHECK(outer == MPIGuard::getInstance());
	}
	int finalized = 1;
	BOOST_REQUIRE_EQUAL(MPI_Finalized(&finalized), MPI_SUCCESS);
	BOOST_CHECK_EQUAL(finalized, 0);
	BOOST_CHECK(outer == MPIGuard::getInstance());
}

BOOST_AUTO_TEST_SUITE_END()

