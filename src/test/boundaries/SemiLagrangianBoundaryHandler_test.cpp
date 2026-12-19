/*
 * SemiLagrangianBoundaryHandler_test.cpp
 *
 *  Created on: 17.11.2016
 *      Author: akraem3m
 */

#include "natrium/boundaries/SemiLagrangianBoundaryHandler.h"

#include <algorithm>
#include <array>
#include <set>

#include "boost/test/unit_test.hpp"

#include "natrium/problemdescription/BoundaryCollection.h"
#include "natrium/advection/SemiLagrangian.h"
#include "natrium/advection/SemiLagrangianTools.h"
#include "natrium/benchmarks/CouetteFlow2D.h"
#include "natrium/benchmarks/CouetteFlow3D.h"
//#include "natrium/benchmarks/CouetteFlowGrad2D.h"
#include "natrium/solver/SolverConfiguration.h"
#include "natrium/solver/CFDSolver.h"
#include "natrium/problemdescription/ProblemDescription.h"
#include "natrium/boundaries/SLFirstOrderBounceBack.h"
#include "natrium/boundaries/VelocityNeqBounceBack.h"
#include "natrium/boundaries/PeriodicBoundary.h"
#include "natrium/benchmarks/PoiseuilleFlow2D.h"

#include "natrium/utilities/BasicNames.h"

using namespace natrium;

BOOST_AUTO_TEST_SUITE(SemiLagrangianBoundaryHandler_test)

BOOST_AUTO_TEST_CASE(BoundaryPointStrictOrdering) {
	using Point = dealii::Point<3>;
	const PointComp<3> less;
	const std::vector<Point> points{
		Point(-1, 0, 0), Point(0, 0, 0), Point(0, 0, 0),
		Point(0, 0, 5e-11), Point(0, 0, 1e-10), Point(0, 1, -1), Point(1, -1, 0)};
	const auto equivalent = [&](const Point& a, const Point& b) {
		return !less(a, b) && !less(b, a);
	};
	for (const auto& a : points) {
		BOOST_CHECK(!less(a, a));
		for (const auto& b : points) {
			BOOST_CHECK(!(less(a, b) && less(b, a)));
			BOOST_CHECK_EQUAL(equivalent(a, b), a == b);
			for (const auto& c : points) {
				if (less(a, b) && less(b, c))
					BOOST_CHECK(less(a, c));
				if (equivalent(a, b) && equivalent(b, c))
					BOOST_CHECK(equivalent(a, c));
			}
		}
	}
	// Coincidence is separate from ordering, even below the distance cutoff.
	BOOST_CHECK(less(points[1], points[3]));
	BOOST_CHECK(less(points[4], points[5]));
	BOOST_CHECK(less(points[5], points[6]));
}

BOOST_AUTO_TEST_CASE(BoundaryHitPermutations) {
	using Point = dealii::Point<2>;
	D2Q9 stencil;
	CouetteFlow2D problem(0.1, 0.1, 2);
	problem.refineAndTransform();
	SemiLagrangian<2> streaming(problem, 2, boost::make_shared<D2Q9>(), 0.001);
	streaming.setupDoFs();
	const auto cell = streaming.getDoFHandler()->begin_active();
	// Two identical hits, one geometrically coincident hit, and a separate
	// pair exactly at the strict cutoff. The clusters do not overlap.
	const std::array<Point, 5> points{Point(0, 0), Point(0, 0), Point(0, 5e-11),
	                                Point(1, 0), Point(1, 1e-10)};
	std::array<size_t, 5> order{0, 1, 2, 3, 4};
	do {
		HitListAtCell<2> hits;
		for (auto i : order) {
			LagrangianPathTracker<2> tracker(i, 1, 1, points[i], points[i], cell);
			hits.addHit(BoundaryHit<2>(tracker, stencil, 2, 0.001));
		}
		BOOST_REQUIRE_EQUAL(hits.size(), 3u);
		BOOST_REQUIRE_EQUAL(hits.n_hits(), points.size());
		std::array<unsigned, 5> counts{};
		for (const auto& group : hits) {
			BOOST_CHECK_EQUAL(group.second.n_hits(), group.first[0] == 0 ? 3u : 1u);
			for (const auto& hit : group.second) {
				const size_t i = hit.getDestination().index;
				BOOST_REQUIRE_LT(i, points.size());
				BOOST_CHECK(hit.getCurrentPoint() == points[i]);
				BOOST_CHECK_LT(group.first.distance(hit.getCurrentPoint()), 1e-10);
				++counts[i];
			}
		}
		for (auto n : counts)
			BOOST_CHECK_EQUAL(n, 1u);
	} while (std::next_permutation(order.begin(), order.end()));
}

BOOST_AUTO_TEST_CASE(SemiLagrangianBoundaryHandler_Construction_test) {
	pout << "SemiLagrangianBoundaryHandler_Construction_test..." << endl;

	double viscosity = 1e-1;
	double u0 = 0.1;
	size_t ref_level = 3;
	size_t fe_order = 2;

	// D2Q9
	boost::shared_ptr<ProblemDescription<2> > couette = boost::make_shared<
			CouetteFlow2D>(viscosity, u0, ref_level);
	couette->refineAndTransform();
	SemiLagrangian<2> streaming(*couette, fe_order, boost::make_shared<D2Q9>(),
			0.001);
	SemiLagrangianBoundaryHandler<2> bh(streaming);

	// D3Q19
	boost::shared_ptr<ProblemDescription<3> > couette3d = boost::make_shared<
			CouetteFlow3D>(viscosity, u0, ref_level);
	couette->refineAndTransform();
	SemiLagrangian<3> streaming_d3q19(*couette3d, fe_order,
			boost::make_shared<D3Q19>(), 0.001);
	SemiLagrangianBoundaryHandler<3> bh_d3q19(streaming_d3q19);

	// D3Q15
	SemiLagrangian<3> streaming_d3q15(*couette3d, fe_order,
			boost::make_shared<D3Q15>(), 0.001);
	SemiLagrangianBoundaryHandler<3> bh_d3q15(streaming_d3q15);

	// D3Q27
	SemiLagrangian<3> streaming_d3q27(*couette3d, fe_order,
			boost::make_shared<D3Q27>(), 0.001);
	SemiLagrangianBoundaryHandler<3> bh_d3q27(streaming_d3q27);

	pout << "done." << endl;
} /* SemiLagrangianBoundaryHandler_Construction_test */

BOOST_AUTO_TEST_CASE(SemiLagrangianBoundaryHandler_addHit_test) {
	pout << "SemiLagrangianBoundaryHandler_addHit_test..." << endl;

	D2Q9 d2q9;

	double viscosity = 1e-1;
	double u0 = 0.1;
	const double dt = 1e-4;
	size_t ref_level = 3;
	size_t fe_order = 2;
	CouetteFlow2D couette(viscosity, u0, ref_level);
	couette.refineAndTransform();
	SemiLagrangian<2> streaming(couette, fe_order, boost::make_shared<D2Q9>(),
			dt);
	streaming.setupDoFs();
	//streaming.setDeltaT(dt);

	BoundaryCollection<2> bc2;
	dealii::Point<2> departure(-1, -1);
	dealii::Point<2> p(0, 0);
	LagrangianPathTracker<2> tracker(1, 1, 1, departure, p,
			streaming.getDoFHandler()->begin_active());
	assert(streaming.getStencil());
	SemiLagrangianBoundaryHandler<2> bh(streaming);
	bh.addHit(tracker, 2);
	BOOST_CHECK(1 == bh.n_cells());

	bh.addHit(tracker, 2);
	BOOST_CHECK(1 == bh.n_cells());

	LagrangianPathTracker<2> tracker2(1, 1, 1, departure, p,
			++(streaming.getDoFHandler()->begin_active()));
	bh.addHit(tracker2, 2);
	BOOST_CHECK(2 == bh.n_cells());

	pout << "done." << endl;
} /* SemiLagrangianBoundaryHandler_addHit_test */

// The Couette domain is the unit square with periodic x and walls at y=0,1.
// Hits belong to the destination DoF owner. Wall cells may occur on several ranks.
static void checkCouetteHits(SemiLagrangian<2>& streaming, size_t wall_cells,
                             size_t expected_hits) {
	const auto& handler = streaming.getBoundaryHandler();
	std::map<dealii::types::global_dof_index, dealii::Point<2>> points;
	streaming.mapDoFsToSupportPoints(points);
	using Destination = std::pair<size_t, size_t>;
	std::set<Destination> expected, observed;
	for (auto i : streaming.getLocallyOwnedDofs()) {
		for (size_t q = 1; q < streaming.getStencil()->getQ(); ++q) {
			const double y = points.at(i)[1] - handler.getTimeStep()
					* streaming.getStencil()->getDirection(q)[1];
			if (y < 0 || y > 1)
				expected.emplace(i, q);
		}
	}

	std::vector<std::string> cells;
	for (const auto& cell : handler.getHitList()) {
		cells.push_back(cell.first->id().to_string());
		BOOST_CHECK(cell.first->face(2)->at_boundary() || cell.first->face(3)->at_boundary());
		for (const auto& point : cell.second)
			for (const auto& hit : point.second) {
				const auto& dest = hit.getDestination();
				observed.emplace(dest.index, dest.direction);
			}
	}
	BOOST_CHECK(observed == expected);
	BOOST_CHECK_EQUAL(handler.n_hits(), expected.size());
	BOOST_CHECK_EQUAL(handler.n_cells(), cells.size());
	std::set<std::string> distinct;
	for (const auto& ids : dealii::Utilities::MPI::all_gather(MPI_COMM_WORLD, cells))
		distinct.insert(ids.begin(), ids.end());
	BOOST_CHECK_EQUAL(distinct.size(), wall_cells);
	BOOST_CHECK_EQUAL(dealii::Utilities::MPI::sum(handler.n_hits(), MPI_COMM_WORLD), expected_hits);
}

BOOST_AUTO_TEST_CASE(SemiLagrangianBoundaryHandler_DataStructures_test) {
	pout << "SemiLagrangianBoundaryHandler_DataStructures_test..." << endl;

	double viscosity = 1e-1;
	double u0 = 0.1;
	size_t ref_level = 3;
	size_t fe_order = 2;
	boost::shared_ptr<ProblemDescription<2> > couette = boost::make_shared<
			CouetteFlow2D>(viscosity, u0, ref_level);
	couette->refineAndTransform();
	SemiLagrangian<2> streaming(*couette, fe_order, boost::make_shared<D2Q9>(),
			0.001);
	streaming.setupDoFs();
    streaming.setDeltaT(0.001);

    streaming.reassemble();

	const size_t wall_cells = 2 * (size_t(1) << ref_level);
	const size_t n_points = 1 * (wall_cells * fe_order + 2);
	const size_t n_undefined_directions = 3;
	checkCouetteHits(streaming, wall_cells, n_points * n_undefined_directions);

	pout << "done." << endl;
} /* SemiLagrangianBoundaryHandler_DataStructures_test */

BOOST_AUTO_TEST_CASE(SemiLagrangianBoundaryHandler_offSupportHits_test) {
	pout << "SemiLagrangianBoundaryHandler_offSupportHits_test..." << endl;

	double viscosity = 1e-1;
	double u0 = 0.1;
	size_t ref_level = 3;
	size_t fe_order = 2;
	boost::shared_ptr<ProblemDescription<2> > couette = boost::make_shared<
			CouetteFlow2D>(viscosity, u0, ref_level);
	couette->refineAndTransform();
	SemiLagrangian<2> streaming(*couette, fe_order, boost::make_shared<D2Q9>(),
			0.063);
	// time step chosen > 0.0625, i.e., second layer of lattice nodes belong to boundary
	streaming.setupDoFs();
    streaming.setDeltaT(0.1);

    streaming.reassemble();

	const size_t wall_cells = 2 * (size_t(1) << ref_level);
	const size_t n_points = 2 * (wall_cells * fe_order + 2);
	const size_t n_undefined_directions = 3;
	checkCouetteHits(streaming, wall_cells, n_points * n_undefined_directions);

	pout << "done." << endl;
} /* SemiLagrangianBoundaryHandler_offSupportHits_test */

BOOST_AUTO_TEST_CASE(SemiLagrangianBoundaryHandler_PoiseuilleBB_test) {
	pout << "SemiLagrangianBoundaryHandler_PoiseuilleBB_test..." << endl;

	// setup test case
	const double CFL = 1.5;
	const double Re = 10;
	const double u_bulk = 0.0001 / 1.5; //1.0;
	const double height = 1.0;
	const double length = 2.0;
	const double orderOfFiniteElement = 2;
	const double Ma = 0.1;
	const double refinement_level = 2;
	bool is_periodic = true;

	/// create CFD problem
	double viscosity = u_bulk * height / Re;
	const double scaling = sqrt(3) * 1.5 * u_bulk / Ma;

	/// setup configuration
	boost::shared_ptr<SolverConfiguration> configuration = boost::make_shared<
			SolverConfiguration>();
	configuration->setSwitchOutputOff(true);
	configuration->setUserInteraction(false);
	configuration->setAdvectionScheme(SEMI_LAGRANGIAN);
	configuration->setSedgOrderOfFiniteElement(orderOfFiniteElement);
	configuration->setStencilScaling(scaling);
	configuration->setCFL(CFL);
	configuration->setConvergenceThreshold(1e-6);
	configuration->setForcingScheme(SHIFTING_VELOCITY);

	// make solver object and run simulation
	boost::shared_ptr<ProblemDescription<2> > problem = boost::make_shared<
			PoiseuilleFlow2D>(viscosity, refinement_level, u_bulk, height,
			length, is_periodic);
	// overwrite boundary conditions
	boost::shared_ptr<BoundaryCollection<2> > bc = boost::make_shared<
			BoundaryCollection<2> >();
	numeric_vector zeroVelocity(2);

	// we have to take care that we do not create a periodic boundary twice
	bc->addBoundary(problem->getBoundaries()->getPeriodicBoundary(0));
    bc->addBoundary(boost::make_shared<VelocityNeqBounceBack<2> >(2, zeroVelocity));
    bc->addBoundary(boost::make_shared<VelocityNeqBounceBack<2> >(3, zeroVelocity));
	problem->setBoundaries(bc);

	CFDSolver<2> solver(configuration, problem);

	//BOOST_CHECK(solver.getVelocity().at(0).norm_sqr() < 1e-10);
	solver.run();
	solver.getSolverStats()->update();
	BOOST_CHECK_GT(solver.getSolverStats()->getMeanVelocityX(), 0.9*u_bulk);
	BOOST_CHECK_LT(solver.getSolverStats()->getMeanVelocityX(), 1.1*u_bulk);

	pout << "done." << endl;
} /* SemiLagrangianBoundaryHandler_PoiseuilleBB_test */

BOOST_AUTO_TEST_CASE(SemiLagrangianBoundaryHandler_Couette_test) {
	pout << "SemiLagrangianBoundaryHandler_Couette_test..." << endl;

	double viscosity = 1e-1;
	double u0 = 0.1;
	size_t ref_level = 3;
	boost::shared_ptr<ProblemDescription<2> > couette = boost::make_shared<
			CouetteFlow2D>(viscosity, u0, ref_level);

	// TODO: finalize
	pout << "done." << endl;
} /* SemiLagrangianBoundaryHandler_Couette_test */

BOOST_AUTO_TEST_SUITE_END()
