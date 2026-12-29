#include "array_ad.h"
#include "unit_test_support.h"
#include "bin_map.h"

using namespace FullPhysics;
BOOST_FIXTURE_TEST_SUITE(bin_map, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  std::vector<double> bin;
  bin.push_back(0.0);
  bin.push_back(1.0);
  bin.push_back(2.0);
  BinMap<int> bm(bin.begin(), bin.end(), 0);
  ++bm[0.5];
  ++bm[0.6];
  ++bm[-0.1];
  ++bm[1.5];
  ++bm[3.0];
  BOOST_CHECK_EQUAL(bm[0.5], 3);
  BOOST_CHECK_EQUAL(bm[1.5], 2);
}
// Origin: plan FT9 step 4a
BOOST_AUTO_TEST_CASE(creator_and_values)
{
  std::vector<double> bin;
  bin.push_back(0.0);
  bin.push_back(1.0);
  bin.push_back(2.0);
  BinMap<ArrayAd<double, 2>> bm(bin.begin(), bin.end(),
                                []() { return ArrayAd<double, 2>(2, 2, 1); });
  bm[0.5].value() = 3.0;
  BOOST_CHECK_EQUAL(bm[0.5].rows(), 2);
  BOOST_CHECK_EQUAL(bm[1.5].rows(), 2);
  BinMap<int> bi(bin.begin(), bin.end(), 0);
  ++bi[0.5];
  ++bi[1.5];
  ++bi[1.6];
  std::vector<int> v = bi.value();
  BOOST_CHECK_EQUAL(static_cast<int>(v.size()), 2);
  BOOST_CHECK_EQUAL(v[0], 1);
  BOOST_CHECK_EQUAL(v[1], 2);
  const BinMap<int>& cbi = bi;
  BOOST_CHECK_EQUAL(cbi[1.5], 2);
}

// Origin: review pass 1, S30
BOOST_AUTO_TEST_CASE(bin_map_empty)
{
  BinMap<int> m;
  const BinMap<int>& mc = m;
  CHECK_THROW_EXCEPTION_CONTAINS(m[1.0], "BinMap has no bins");
  CHECK_THROW_EXCEPTION_CONTAINS(mc[1.0], "BinMap has no bins");
}

BOOST_AUTO_TEST_SUITE_END()
