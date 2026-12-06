#
# Copyright 2016-2026 Universidad Complutense de Madrid
#
# This file is part of Megara DRP
#
# SPDX-License-Identifier: GPL-3.0-or-later
# License-Filename: LICENSE.txt
#


# Values for recipe Trace
# Relative threshold for each VPH in LCB
vph_thr = {
    "LCB": {
        "LR-U": 0.02,
        "LR-B": 0.02,
        "LR-V": 0.02,
        "LR-R": 0.10,
        "LR-I": 0.27,
        "LR-Z": 0.27,
        "MR-U": 0.05,
        "MR-UB": 0.05,
        "MR-B": 0.05,
        "MR-VR": 0.05,
        "MR-G": 0.05,
        "MR-V": 0.02,
        "MR-R": 0.05,
        "MR-RI": 0.05,
        "MR-I": 0.05,
        "MR-Z": 0.05,
        "HR-I": 0.20,
    },
    "MOS": {
        "LR-U": 0.02,
        "LR-B": 0.02,
        "LR-V": 0.02,
        "LR-R": 0.10,
        "LR-I": 0.27,
        "LR-Z": 0.27,
        "MR-U": 0.05,
        "MR-UB": 0.05,
        "MR-B": 0.05,
        "MR-G": 0.05,
        "MR-V": 0.02,
        "MR-VR": 0.05,
        "MR-R": 0.10,
        "MR-RI": 0.10,
        "MR-I": 0.05,
        "MR-Z": 0.05,
        "HR-I": 0.20,
    },
}


# Values for recipe FocusSpectrograph: peaks of the extracted RSS
# over flux_limit are not used
vph_thr_arc = {
    "LCB": {
        "LR-U": {"flux_limit": 200000},
        "LR-B": {"flux_limit": 200000},
        "LR-V": {"flux_limit": 200000},
        "LR-R": {"flux_limit": 200000},
        "LR-I": {"flux_limit": 200000},
        "LR-Z": {"flux_limit": 200000},
        "MR-U": {"flux_limit": 200000},
        "MR-UB": {"flux_limit": 200000},
        "MR-B": {"flux_limit": 200000},
        "MR-G": {"flux_limit": 200000},
        "MR-V": {"flux_limit": 200000},
        "MR-VR": {"flux_limit": 200000},
        "MR-R": {"flux_limit": 200000},
        "MR-RI": {"flux_limit": 200000},
        "MR-I": {"flux_limit": 200000},
        "MR-Z": {"flux_limit": 200000},
        "HR-R": {"flux_limit": 200000},
        "HR-I": {"flux_limit": 200000},
    },
    "MOS": {
        "LR-U": {"flux_limit": 200000},
        "LR-B": {"flux_limit": 200000},
        "LR-V": {"flux_limit": 200000},
        "LR-R": {"flux_limit": 200000},
        "LR-I": {"flux_limit": 200000},
        "LR-Z": {"flux_limit": 200000},
        "MR-U": {"flux_limit": 200000},
        "MR-UB": {"flux_limit": 200000},
        "MR-B": {"flux_limit": 200000},
        "MR-G": {"flux_limit": 200000},
        "MR-V": {"flux_limit": 200000},
        "MR-VR": {"flux_limit": 200000},
        "MR-R": {"flux_limit": 200000},
        "MR-RI": {"flux_limit": 200000},
        "MR-I": {"flux_limit": 200000},
        "MR-Z": {"flux_limit": 200000},
        "HR-R": {"flux_limit": 200000},
        "HR-I": {"flux_limit": 200000},
    },
}


# FIXED values for arc calibration
WLCALIB_PARAMS = {
    "LCB": {
        "LR-U": {"crval": 3620, "cdelt": 0.186, "crpix": 1.0, "npix": 4300, "cunit": "Angstrom"},
        "LR-B": {"crval": 4280.0, "cdelt": 0.23, "crpix": 1.0, "npix": 4300, "cunit": "Angstrom"},
        "LR-V": {"crval": 5060.0, "cdelt": 0.27, "crpix": 1.0, "npix": 4300, "cunit": "Angstrom"},
        "LR-R": {"crval": 6030.0, "cdelt": 0.31, "crpix": 1.0, "npix": 4300, "cunit": "Angstrom"},
        "LR-I": {"crval": 7140.0, "cdelt": 0.37, "crpix": 1.0, "npix": 4300, "cunit": "Angstrom"},
        "LR-Z": {"crval": 7960.0, "cdelt": 0.41, "crpix": 1.0, "npix": 4300, "cunit": "Angstrom"},
        "MR-U": {"crval": 3905.0, "cdelt": 0.089, "crpix": 1.0, "npix": 4300, "cunit": "Angstrom"},
        "MR-UB": {"crval": 4210.0, "cdelt": 0.10, "crpix": 1.0, "npix": 4300, "cunit": "Angstrom"},
        "MR-B": {"crval": 4568.0, "cdelt": 0.11, "crpix": 1.0, "npix": 4300, "cunit": "Angstrom"},
        "MR-G": {"crval": 4944.0, "cdelt": 0.122, "crpix": 1.0, "npix": 4300, "cunit": "Angstrom"},
        "MR-V": {"crval": 5375.0, "cdelt": 0.132, "crpix": 1.0, "npix": 4300, "cunit": "Angstrom"},
        "MR-VR": {"crval": 5850.0, "cdelt": 0.145, "crpix": 1.0, "npix": 4300, "cunit": "Angstrom"},
        "MR-R": {"crval": 6210.0, "cdelt": 0.16, "crpix": 1.0, "npix": 4300, "cunit": "Angstrom"},
        "MR-RI": {"crval": 6735.0, "cdelt": 0.17, "crpix": 1.0, "npix": 4300, "cunit": "Angstrom"},
        "MR-I": {"crval": 7360.0, "cdelt": 0.1845, "crpix": 1.0, "npix": 4300, "cunit": "Angstrom"},
        "MR-Z": {"crval": 8770.0, "cdelt": 0.225, "crpix": 1.0, "npix": 4300, "cunit": "Angstrom"},
        "HR-R": {"crval": 6390.0, "cdelt": 0.0974, "crpix": 1.0, "npix": 4300, "cunit": "Angstrom"},
        "HR-I": {"crval": 8350.0, "cdelt": 0.13, "crpix": 1.0, "npix": 4300, "cunit": "Angstrom"},
    },
    "MOS": {
        "LR-U": {"crval": 3620, "cdelt": 0.186, "crpix": 1.0, "npix": 4300, "cunit": "Angstrom"},
        "LR-B": {"crval": 4280.0, "cdelt": 0.23, "crpix": 1.0, "npix": 4300, "cunit": "Angstrom"},
        "LR-V": {"crval": 5060.0, "cdelt": 0.27, "crpix": 1.0, "npix": 4300, "cunit": "Angstrom"},
        "LR-R": {"crval": 6030.0, "cdelt": 0.31, "crpix": 1.0, "npix": 4300, "cunit": "Angstrom"},
        "LR-I": {"crval": 7140.0, "cdelt": 0.37, "crpix": 1.0, "npix": 4300, "cunit": "Angstrom"},
        "LR-Z": {"crval": 7960.0, "cdelt": 0.41, "crpix": 1.0, "npix": 4300, "cunit": "Angstrom"},
        "MR-U": {"crval": 3905.0, "cdelt": 0.089, "crpix": 1.0, "npix": 4300, "cunit": "Angstrom"},
        "MR-UB": {"crval": 4210.0, "cdelt": 0.10, "crpix": 1.0, "npix": 4300, "cunit": "Angstrom"},
        "MR-B": {"crval": 4568.0, "cdelt": 0.11, "crpix": 1.0, "npix": 4300, "cunit": "Angstrom"},
        "MR-G": {"crval": 4944.0, "cdelt": 0.122, "crpix": 1.0, "npix": 4300, "cunit": "Angstrom"},
        "MR-V": {"crval": 5375.0, "cdelt": 0.132, "crpix": 1.0, "npix": 4300, "cunit": "Angstrom"},
        "MR-VR": {"crval": 5850.0, "cdelt": 0.145, "crpix": 1.0, "npix": 4300, "cunit": "Angstrom"},
        "MR-R": {"crval": 6210.0, "cdelt": 0.16, "crpix": 1.0, "npix": 4300, "cunit": "Angstrom"},
        "MR-RI": {"crval": 6735.0, "cdelt": 0.17, "crpix": 1.0, "npix": 4300, "cunit": "Angstrom"},
        "MR-I": {"crval": 7360.0, "cdelt": 0.1845, "crpix": 1.0, "npix": 4300, "cunit": "Angstrom"},
        "MR-Z": {"crval": 8770.0, "cdelt": 0.225, "crpix": 1.0, "npix": 4300, "cunit": "Angstrom"},
        "HR-R": {"crval": 6390.0, "cdelt": 0.0974, "crpix": 1.0, "npix": 4300, "cunit": "Angstrom"},
        "HR-I": {"crval": 8350.0, "cdelt": 0.13, "crpix": 1.0, "npix": 4300, "cunit": "Angstrom"},
    },
}
