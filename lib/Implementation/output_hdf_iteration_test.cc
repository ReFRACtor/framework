#include "unit_test_support.h"
#include "output_hdf_iteration.h"
#include "solver_finished_fixture.h"
#include <cerrno>

using namespace FullPhysics;
using namespace blitz;

class CalcDataIter {
public:
  int d_val() const {return d;}
  int d_val_fake_error() const {throw Exception("fake error");}
  Array<int, 2> a_val() const {return a;}
  int d;
  Array<int, 2> a;
};

BOOST_FIXTURE_TEST_SUITE(output_hdf_iteration, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  boost::shared_ptr<HdfFileGenerating> 
    hf(new HdfFileGenerating("output_hdf_iteration.h5"));
  add_file_to_cleanup("output_hdf_iteration.h5");
  OutputHdfIteration h(hf);
  boost::shared_ptr<CalcDataIter> c1(new CalcDataIter);
  h.register_data_source("/Test/d_val", &CalcDataIter::d_val, c1);
  h.register_data_source("/Test/a_val", &CalcDataIter::a_val, c1);
  c1->d = 1;
  c1->a.resize(2, 3);
  c1->a = 
    1,2,3,
    4,5,6;
  h.write();
  c1->d = 2;
  c1->a =
    7,8,9,
    10,11,12;
  h.write();
  h.close();
  hf->close();
  HdfFile hread("output_hdf_iteration.h5");
  Array<int, 2> d_expect(1, 2);
  d_expect = 1, 2;
  Array<int, 4> a_expect(1, 2, 2, 3);
  a_expect = 
    1,2,3,
    4,5,6,

    7,8,9,
    10,11,12;
  Array<int, 2> d_read(hread.read_field<int, 2>("/Iteration/Test/d_val"));
  Array<int, 4> a_read(hread.read_field<int, 4>("/Iteration/Test/a_val"));
  BOOST_CHECK_MATRIX_CLOSE(d_read, d_expect);
  BOOST_CHECK_MATRIX_CLOSE(a_read, a_expect);
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(bigger_iterations)
{
  // A later iteration with a bigger array makes the stored array grow.
  // bug 164: a smaller later iteration aborts in a Debug build
  // (output_hdf_iteration.cc:48,53 RectDomain(lower, dt.shape()) has
  // an inclusive upper bound, so the destination is one larger than dt
  // in each dimension), so only growth is checked
  boost::shared_ptr<HdfFileGenerating> 
    hf(new HdfFileGenerating("output_hdf_iteration_size.h5"));
  add_file_to_cleanup("output_hdf_iteration_size.h5");
  OutputHdfIteration h(hf);
  BOOST_CHECK_EQUAL(h.print_to_string(), "OutputHdfIteration");
  boost::shared_ptr<CalcDataIter> c1(new CalcDataIter);
  h.register_data_source("/Test/a_val", &CalcDataIter::a_val, c1);
  c1->a.resize(2, 3);
  c1->a = 
    1,2,3,
    4,5,6;
  h.write();
  c1->a.resize(3, 3);
  c1->a = 7;
  h.write();
  h.close();
  hf->close();
  HdfFile hread("output_hdf_iteration_size.h5");
  Array<int, 4> a_read(hread.read_field<int, 4>("/Iteration/Test/a_val"));
  BOOST_CHECK_EQUAL(a_read.extent(secondDim), 2);
  BOOST_CHECK_EQUAL(a_read.extent(thirdDim), 3);
  BOOST_CHECK_EQUAL(a_read.extent(fourthDim), 3);
  BOOST_CHECK_EQUAL(a_read(0, 0, 1, 2), 6);
  BOOST_CHECK_EQUAL(a_read(0, 1, 2, 2), 7);
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(error_abandons_file)
{
  boost::shared_ptr<HdfFileGenerating> 
    hf(new HdfFileGenerating("output_hdf_iteration_err.h5"));
  add_file_to_cleanup("output_hdf_iteration_err.h5");
  add_file_to_cleanup("output_hdf_iteration_err.h5.error");
  OutputHdfIteration h(hf);
  boost::shared_ptr<CalcDataIter> c1(new CalcDataIter);
  c1->d = 3;
  h.register_data_source("/Test/d_val", &CalcDataIter::d_val_fake_error, c1);
  h.write_best_attempt();
  h.close();
  hf->close();
  // The normal file is abandoned
  BOOST_CHECK(fopen("output_hdf_iteration_err.h5", "r") == 0);
  BOOST_CHECK_EQUAL(errno, ENOENT);
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_FIXTURE_TEST_SUITE(output_hdf_iteration_solver, SolverFinishedFixture)

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(observe_solver)
{
  boost::shared_ptr<HdfFileGenerating> 
    hf(new HdfFileGenerating("output_hdf_iteration_solver.h5"));
  add_file_to_cleanup("output_hdf_iteration_solver.h5");
  OutputHdfIteration h(hf);
  boost::shared_ptr<CalcDataIter> c1(new CalcDataIter);
  c1->d = 5;
  h.register_data_source("/Test/d_val", &CalcDataIter::d_val, c1);
  // A solver update writes one iteration
  h.notify_update(*solver);
  c1->d = 6;
  h.notify_update(*solver);
  h.close();
  hf->close();
  HdfFile hread("output_hdf_iteration_solver.h5");
  Array<int, 2> d_read(hread.read_field<int, 2>("/Iteration/Test/d_val"));
  Array<int, 2> d_expect(1, 2);
  d_expect = 5, 6;
  BOOST_CHECK_MATRIX_CLOSE(d_read, d_expect);
}

BOOST_AUTO_TEST_SUITE_END()
