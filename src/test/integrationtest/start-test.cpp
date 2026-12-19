/**
 * @file start-test.cpp
 * @short Execute integration test cases
 * @date 29.01.2015
 * @author Andreas Kraemer, Bonn-Rhein-Sieg University of Applied Sciences, Sankt Augustin
 */

#include <fstream>
#include <iomanip>
#include <string>
#include <stdexcept>
#include <time.h>
#include <stdlib.h>

#include "IntegrationTestCases.h"

#include "natrium/utilities/BasicNames.h"
#include "natrium/utilities/HtmlTrace.h"
#include "natrium/utilities/MPIScope.h"

using namespace natrium;

void print_line_html(IntegrationTestCases::TestResult& result,
		std::ofstream& html) {

	if (is_MPI_rank_0()) {
//////////////////////
// Print html trace //
//////////////////////
		size_t n = result.quantity.size();
		assert(n > 0);

		//begin line
		html << "  <tr align=\"center\">\n";
		html << "    <td rowspan='" << n << "'>" << result.id << "</td>\n";
		html << "    <td rowspan='" << n << "'>" << result.name << "</td>\n";

		// quantity name (first measured qty)
		html << "    <td>" << result.quantity.at(0) << "</td>\n";
		// expected value
		html << "    <td>" << result.expected.at(0) << "</td>\n";
		// simulated value
		if (fabs(result.outcome.at(0) - result.expected.at(0))
				<= result.threshold.at(0)) {
			html << "    <td bgcolor='LightGreen'>" << result.outcome.at(0)
					<< "</td>\n";
		} else {
			html << "    <td bgcolor='red'>" << result.outcome.at(0)
					<< "</td>\n";
		}
		// success
		if (result.success) {
			html << "    <td rowspan='" << n
					<< "' bgcolor='LightGreen' align='center'> + </td>\n";
		} else {
			html << "    <td rowspan='" << n
					<< "' bgcolor='red' align='center'> - </td>\n";
		}
		// time
		html << "    <td rowspan='" << n << "'> " << result.time << "</td>\n";
		// details
		html << "    <td rowspan='" << n << "'> " << result.details
				<< "</td>\n";
		// error details
		if (result.success) {
			html << "    <td rowspan='" << n << "'> </td>\n";
		} else {
			html << "    <td rowspan='" << n << "' bgcolor='red'> "
					<< result.error_msg->str().c_str() << "</td>\n";
		}
		//end line
		html << "  </tr>\n";

		// other measured quantities
		for (size_t i = 1; i < n; i++) {
			//begin line
			html << "  <tr align=\"center\">\n";
			// quantity name
			html << "    <td>" << result.quantity.at(i) << "</td>\n";
			// expected value
			html << "    <td>" << result.expected.at(i) << "</td>\n";
			// simulated value
			if (fabs(result.outcome.at(i) - result.expected.at(i))
					<= result.threshold.at(i)) {
				html << "    <td bgcolor='LightGreen'>" << result.outcome.at(i)
						<< "</td>\n";
			} else {
				html << "    <td bgcolor='red'>" << result.outcome.at(i)
						<< "</td>\n";
			}
			//end line
			html << "  </tr>\n";
		}
		html.flush();
	} /*	if (0 == dealii::Utilities::MPI::this_mpi_process(MPI_COMM_WORLD)) */

}

bool print_result(IntegrationTestCases::TestResult& result, std::ofstream & out, bool errors){
	bool err = errors;
	print_line_html(result, out);
	if (result.success) {
		pout << "-  " << result.name << " ... " << "OK." << endl;
	} else {
		pout << "-  " << result.name << " ... " << "Error: "
				<< result.error_msg->str().c_str()
				<< " See natrium.html for details." << endl;
		err = true;
	}
	return err;
}


// CTest launches each case separately so that MPI_Abort in one case
// cannot prevent the remaining cases from running.
int main(int argc, char **argv) {
	MPIScope mpi_scope(argc, argv);
	using namespace IntegrationTestCases;
	struct Case {
		const char *id;
		TestResult (*run)();
	};
	const Case cases[] = {
		{"15", [] { return ConvergenceTestMovingWall(SEMI_LAGRANGIAN); }},
		{"14.bgk", [] { return ConvergenceTestCollisionSchemes(CollisionCase::bgk); }},
		{"14.incompressible", [] { return ConvergenceTestCollisionSchemes(CollisionCase::incompressible); }},
		{"14.steady", [] { return ConvergenceTestCollisionSchemes(CollisionCase::steady); }},
		{"14.mrt", [] { return ConvergenceTestCollisionSchemes(CollisionCase::mrt); }},
		{"14.regularized", [] { return ConvergenceTestCollisionSchemes(CollisionCase::regularized); }},
		{"13", [] { return ConvergenceTestSemiLagrangianAdvectionNonsmooth(); }},
		{"12", [] { return ConvergenceTestSemiLagrangianAdvectionSmooth(); }},
		{"11", [] { return ConvergenceTestSemiLagrangianPeriodic(); }},
		{"10", [] { return ConvergenceTestForcingSchemes3D(); }},
		{"9", [] { return ConvergenceTestForcingSchemes2D(); }},
		{"8", [] { return ConvergenceTestMovingWall(SEDG); }},
		{"7", [] { return ConvergenceTest3D(); }},
		{"6", [] { return ConvergenceTestDealIIWrapper(); }},
		{"5", [] { return ConvergenceTestExponentialLBM(); }},
		{"4", [] { return ConvergenceTestImplicitLBM(); }},
		{"3", [] { return ConvergenceTestPeriodic(); }},
		{"2", [] { return ConvergenceSEDGLinearAdvectionNonsmooth(); }},
		{"1", [] { return ConvergenceSEDGLinearAdvectionSmooth(); }},
	};
	const bool all = argc == 1;
	if (!all && (argc != 3 || std::string(argv[1]) != "--case")) {
		pout << "Usage: NATriuM_Test [--case ID]" << endl;
		return 2;
	}
	const std::string filter = all ? "" : argv[2];
	bool found = false;
	bool errors = false;
	HtmlTrace htmlTrace(is_MPI_rank_0());
	for (const auto &test : cases) {
		const std::string id(test.id);
		if (!all && filter != id && !(filter == "14" && id.find("14.") == 0))
			continue;
		found = true;
		pout << "Running integration case " << id << endl;
		try {
			auto result = test.run();
			if (result.quantity.empty())
				throw std::runtime_error("No measurements returned");
			for (size_t i = 0; i < result.quantity.size(); ++i)
				pout << std::setprecision(17) << "VALUE\t" << result.id << '\t'
				     << result.quantity.at(i) << '\t' << result.expected.at(i) << '\t'
				     << result.threshold.at(i) << '\t' << result.outcome.at(i) << endl;
			errors = print_result(result, htmlTrace.getHtml(), errors);
		} catch (const std::exception &error) {
			pout << "Integration case " << id << " failed: " << error.what() << endl;
			errors = true;
		}
	}
	if (!found) {
		pout << "Unknown integration case " << filter << endl;
		return 2;
	}
	if (dealii::Utilities::MPI::max(static_cast<int>(errors), MPI_COMM_WORLD)) {
		pout << "Integration failures detected. See natrium.html and the log." << endl;
		return 1;
	}
	pout << "All tests passed. No errors detected." << endl;
	return 0;
}
