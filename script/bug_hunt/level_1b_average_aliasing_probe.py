#!/usr/bin/env python3
# F0 step 9a (found reading Level1bAverage for bug 184): Level1bAverage::radiance
# takes the first Level1b's radiance with Array<double, 1> rad(t.data()), a
# reference, and adds the others into it. If the first Level1b hands out its
# own storage (Level1bCache returns its stored SpectralRange, which shares
# the data), each call of the average changes the first Level1b's radiance.
# Prints the first Level1b's radiance before and after two calls.
import os

import numpy as np
import refractor.framework as rf

data = os.environ.get("srcdir", "/data2/smythdata/refractor-framework") + \
    "/test/unit/data/in/common/l1b_example_data.h5"
l1b = rf.ExampleLevel1b(rf.HdfFile(data), "2014090915251774")
cache = rf.Level1bCache(l1b)
avg = rf.Level1bAverage([cache, rf.Level1bScaleRadiance(l1b, np.array([2.0, 2.0, 2.0]))])
before = np.array(cache.radiance(0).data)
a1 = np.array(avg.radiance(0).data)
a2 = np.array(avg.radiance(0).data)
after = np.array(cache.radiance(0).data)
print("cache radiance[0:3] before:", before[:3])
print("average, first call [0:3]: ", a1[:3])
print("average, second call [0:3]:", a2[:3])
print("cache radiance[0:3] after: ", after[:3])
print("cache changed by the average:", not np.array_equal(before, after))
