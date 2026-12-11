#!/usr/bin/env python
"""Write the OSS tests' input and their reference output from refractor-muses.

framework's OSS classes (lib/Implementation/oss_*) and refractor-muses'
MusesOssHandle (refractor-muses/python/refractor/muses/muses_oss_handle.py)
both call liboss (the muses-oss conda package). The C++ tests in the oss
build variant run framework's classes on the input written here and compare
with what MusesOssHandle gives for the same input, which is the code used in
production.

Run in refractor-build-supplement's muses-env (which has liboss and
refractor.framework), with refractor-muses' source first on the path, e.g.

  env -i HOME=$HOME PATH=$HOME/.pixi/bin:/usr/bin:/bin \\
    PYTHONPATH=../refractor-muses/python \\
    pixi run --manifest-path ../muses-env python script/make_oss_reference.py \\
      --oss-data-dir ../refractor_test_data/OSP/OSS_FM

It writes test/unit/data/in/oss/oss_airs_input.h5 and
test/unit/data/expected/oss_interface/oss_airs_reference.h5. Arrays are stored
in framework's (C order) shapes: what OssModifiedOutputs holds.

--single-init calls cppinitwrapper once, where MusesOssHandle calls it twice
the first time in a process (MUSESCI-1240); the output then goes to the file
given by --output, to compare the two.
"""
import argparse
import sys
from pathlib import Path

import h5py
import numpy as np

SRC = Path(__file__).resolve().parent.parent

# The OSP files, relative to refractor_test_data/OSP/OSS_FM
INSTRUMENT_DIR = "AIRS/2017-07"
SEL_FILE = "aqua-airs-B1B2B3-unapod-loc-clear-23V-M12.4-v1.0.train.sel"
OD_FILE = "aqua-airs-B1B2B3-unapod-loc-clear-23V-M12.4-v1.0.train.lut"
SOL_FILE = "newkur.dat"
FIX_FILE = "default.dat"

GASES = ["H2O", "CO2", "O3", "N2O", "CO", "CH4"]
JACOBIAN_GASES = ["H2O", "O3"]
# Every CHANNEL_STEP'th OSS channel, so the reference stays small; the
# second sensor takes the ones in between, offset by CHANNEL_STEP // 2.
CHANNEL_STEP = 20


def make_input() -> dict:
    """A plain mid-latitude atmosphere: pressure from the surface up (the order
    OSS wants), temperature from the 1976 standard atmosphere's lapse rates,
    smooth gas profiles."""
    nlev = 50
    pressure = np.logspace(np.log10(1013.25), np.log10(0.1), nlev)
    z = -7.0 * np.log(pressure / 1013.25)  # km, scale height 7 km
    zb = [0, 11, 20, 32, 47, 51, 71, 200]
    lapse = [-6.5, 0.0, 1.0, 2.8, 0.0, -2.8, -2.0]
    tb = [288.15]
    for i in range(len(lapse)):
        tb.append(tb[-1] + lapse[i] * (zb[i + 1] - zb[i]))
    temp = np.empty(nlev)
    for j, zz in enumerate(z):
        i = np.searchsorted(zb, zz, side="right") - 1
        temp[j] = tb[i] + lapse[i] * (zz - zb[i])
    vmr = {
        "H2O": np.maximum(1.2e-2 * np.exp(-z / 2.2), 4e-6),
        "CO2": np.full(nlev, 4.1e-4),
        "O3": 8e-6 * np.exp(-(((z - 25.0) / 7.0) ** 2)) + 3e-8,
        "N2O": np.where(z < 15, 3.3e-7, 3.3e-7 * np.exp(-(z - 15) / 10)),
        "CO": np.maximum(1.1e-7 * np.exp(-z / 15), 1e-8),
        "CH4": np.where(z < 15, 1.9e-6, 1.9e-6 * np.exp(-(z - 15) / 25)),
    }
    vmr_gas = np.array([vmr[g] for g in GASES])  # (gas, level)
    surf_grid = np.linspace(640.0, 2700.0, 42)
    emis = 0.97 + 0.02 * np.sin(surf_grid / 300.0)
    cld_grid = np.array([600.0, 1200.0, 2000.0, 3000.0])
    ext_cld = np.array([1e-3, 1.2e-3, 1.5e-3, 1.1e-3])
    return {
        "pressure": pressure.astype(np.float32),
        "temperature": temp.astype(np.float32),
        "vmr_gas": vmr_gas.astype(np.float32),
        "surface_grid": surf_grid.astype(np.float32),
        "emissivity": emis.astype(np.float32),
        "cloud_grid": cld_grid.astype(np.float32),
        "cloud_extinction": ext_cld.astype(np.float32),
        "skin_temperature": np.float32(295.0),
        "scale_cloud": np.float32(0.1),
        "pressure_cloud": np.float32(500.0),
        "observation_zenith": np.float32(10.0),
        "solar_zenith": np.float32(90.0),
        "latitude": np.float32(34.2),
        "surface_altitude": np.float32(100.0),
        "lambertian": np.int32(1),
        "min_extinction_cloud": np.float32(1e-7),
    }


class FileHelper:
    """MusesOssHandle.oss_init tells an InputFileHelper what it reads"""

    def notify_file_input(self, f):
        pass


def run_refractor_muses(inp: dict, oss_dir: Path, single_init: bool) -> dict:
    import refractor.framework as rf
    from refractor.muses import StateElementIdentifier

    mod = sys.modules["refractor.muses.muses_oss_handle"]
    h = mod.muses_oss_handle
    if not h.have_liboss:
        raise RuntimeError(h.library_error_message)
    if single_init:
        h.first_oss_initialize = False
    d = oss_dir / INSTRUMENT_DIR
    species = [StateElementIdentifier(g) for g in GASES]
    jac = [StateElementIdentifier(g) for g in JACOBIAN_GASES]
    h.oss_init(
        FileHelper(),
        jac,
        species,
        inp["pressure"].shape[0],
        inp["surface_grid"].shape[0],
        str(d / SEL_FILE),
        str(d / OD_FILE),
        str(d / SOL_FILE),
        str(d / FIX_FILE),
    )
    if [s.oss_species_name for s in h.atm_spec] != GASES:
        raise RuntimeError(f"refractor-muses dropped a gas: {h.atm_spec}")
    freq_oss = np.array(h.freq_oss)
    res = {"freq_oss": freq_oss}
    unit = rf.Unit("W / (m^2 sr cm^-1)")
    for sensor, start in ((0, 0), (1, CHANNEL_STEP // 2)):
        wn = freq_oss[start::CHANNEL_STEP].astype(np.float64)
        h.oss_channel_select(rf.SpectralDomain(wn, rf.Unit("cm^-1")))
        (rad, dtemp, dtsur, dlog_vmr, demis, drefl, dlog_pcld, dlog_ext) = (
            h.oss_forward_model(
                float(inp["skin_temperature"]),
                float(inp["scale_cloud"]),
                float(inp["pressure_cloud"]),
                float(inp["observation_zenith"]),
                float(inp["solar_zenith"]),
                float(inp["latitude"]),
                float(inp["surface_altitude"]),
                int(inp["lambertian"]),
                inp["pressure"],
                inp["temperature"],
                inp["vmr_gas"].T,
                inp["surface_grid"],
                inp["emissivity"],
                inp["cloud_grid"],
                inp["cloud_extinction"],
                unit,
            )
        )
        # refractor-muses' arrays are Fortran ordered (level, channel, gas);
        # framework's blitz arrays are the same memory in reverse index order.
        res[f"sensor_{sensor}/wavenumber"] = freq_oss[start::CHANNEL_STEP]
        res[f"sensor_{sensor}/y"] = rad
        res[f"sensor_{sensor}/xk_temp"] = dtemp.T
        res[f"sensor_{sensor}/xk_tskin"] = dtsur
        res[f"sensor_{sensor}/xk_out_gas"] = dlog_vmr.transpose(2, 1, 0)
        res[f"sensor_{sensor}/xk_em"] = demis.T
        res[f"sensor_{sensor}/xk_rf"] = drefl.T
        res[f"sensor_{sensor}/xk_cldln_pres"] = dlog_pcld
        res[f"sensor_{sensor}/xk_cldln_ext"] = dlog_ext.T
    # Clear sky, with the cloud input OssForwardModel passes (no cloud: scale
    # and pressure 0, two cloud points of extinction 0), on sensor 0's channels
    wn = freq_oss[0::CHANNEL_STEP].astype(np.float64)
    h.oss_channel_select(rf.SpectralDomain(wn, rf.Unit("cm^-1")))
    out = h.oss_forward_model(
        float(inp["skin_temperature"]), 0.0, 0.0,
        float(inp["observation_zenith"]), float(inp["solar_zenith"]),
        float(inp["latitude"]), float(inp["surface_altitude"]),
        int(inp["lambertian"]), inp["pressure"], inp["temperature"],
        inp["vmr_gas"].T, inp["surface_grid"], inp["emissivity"],
        np.zeros(2, dtype=np.float32), np.zeros(2, dtype=np.float32), unit,
    )
    res["clear/wavenumber"] = freq_oss[0::CHANNEL_STEP]
    for k, v in zip(("y", "xk_temp", "xk_tskin", "xk_out_gas", "xk_em",
                     "xk_rf", "xk_cldln_pres", "xk_cldln_ext"), out):
        res[f"clear/{k}"] = v if v.ndim == 1 else (
            v.transpose(2, 1, 0) if v.ndim == 3 else v.T)
    h.oss_cleanup()
    return res


def write(fname: Path, data: dict, attrs: dict) -> None:
    fname.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(fname, "w") as f:
        for k, v in data.items():
            f.create_dataset(k, data=v)
        for k, v in attrs.items():
            f.attrs[k] = v


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--oss-data-dir", type=Path, required=True)
    parser.add_argument("--single-init", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    inp = make_input()
    if not args.single_init:
        write(
            SRC / "test/unit/data/in/oss/oss_airs_input.h5",
            inp,
            {
                "gas_names": " ".join(GASES),
                "jacobian_gas_names": " ".join(JACOBIAN_GASES),
                "description": "Written by script/make_oss_reference.py",
            },
        )
    res = run_refractor_muses(inp, args.oss_data_dir, args.single_init)
    out = args.output or (
        SRC / "test/unit/data/expected/oss_interface/oss_airs_reference.h5"
    )
    write(
        out,
        res,
        {
            "description": "refractor-muses MusesOssHandle output for "
            "test/unit/data/in/oss/oss_airs_input.h5, written by "
            "script/make_oss_reference.py",
            "single_init": int(args.single_init),
            "oss_files": f"{INSTRUMENT_DIR}/{SEL_FILE}, {OD_FILE}, {SOL_FILE}, {FIX_FILE}",
        },
    )
    for k in sorted(res):
        v = res[k]
        print(k, v.shape, float(np.nanmin(v)), float(np.nanmax(v)),
              "nan" if np.isnan(v).any() else "")


if __name__ == "__main__":
    main()
