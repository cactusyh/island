"""Black et al. Model #3, DOI 10.1021/acs.jpcb.7b00891, SI S3–S6.

Values are SI kcal/mol, Angstrom, degrees; harmonic angle K uses radians.
The authors' PFEs.xml 1.0.1 confirms this despite SI's degree^-2 header.
No wildcard or generic OPLS fallback is part of this model.
"""

PAPER_SHA256 = "3952661d8d8227f577c736da9534e8204977ac7cfcbe684c50c5bab50dde3932"
SI_SHA256 = "efbdd48d0618b7210e6ecedccb03acd073585f22f9c232137ffe214d15c78171"
AUTHOR_REVISION = "d073275a209c9d03bf6e48b0960cdaf27cfe6f62"
MODEL = "black2017-pfpe-model3-v1"

# Atomic masses from the author XML (g/mol); no isotope extension.
MASSES = {"C": 12.01100, "O": 15.99940, "F": 18.99840, "H": 1.00800}

# epsilon, sigma, charge, bonded class, element
ATOMS = {
    "ether_O": (0.152, 2.790, -0.400, "O", "O"),
    "OCF3": (0.066, 3.500, 0.560, "CF", "C"),
    "RCF3": (0.066, 3.500, 0.360, "CF", "C"),
    "OCF2O": (0.066, 3.500, 0.640, "CF", "C"),
    "OCF2R": (0.066, 3.500, 0.440, "CF", "C"),
    "RCF2R": (0.066, 3.500, 0.240, "CF", "C"),
    "OCFR2": (0.066, 3.500, 0.320, "CF", "C"),
    "F": (0.053, 2.950, -0.120, "F", "F"),
    "zdol_CF2": (0.062, 3.250, 0.526, "CF", "C"),
    "zdol_F": (0.061, 2.940, -0.206, "F", "F"),
    "zdol_CH2": (0.066, 3.500, 0.126, "CH", "C"),
    "zdol_CH": (0.030, 2.500, 0.083, "H", "H"),
    "zdol_OH": (0.170, 3.070, -0.635, "OH", "O"),
    "zdol_HO": (0.0, 0.0, 0.429, "HO", "H"),
}
BONDS = {
    "CF-O": (320.0, 1.360),
    "CF-F": (367.0, 1.332),
    "CF-CF": (268.0, 1.529),
    # SI S3 explicitly says C-C, including the CF-CH Zdol junction.
    "CF-CH": (268.0, 1.529),
    "CH-H": (340.0, 1.090),
    "CH-OH": (320.0, 1.410),
    "OH-HO": (553.0, 0.945),
}
ANGLES = {
    "CF-O-CF": (60.0, 121.4),
    "O-CF-F": (50.0, 110.7),
    "O-CF-O": (92.6, 105.0),
    "O-CF-CF": (50.0, 107.8),
    # SI S3 O-CF-C includes Zdol's O-CF-CH; author XML omits this row.
    "O-CF-CH": (50.0, 107.8),
    "F-CF-F": (77.0, 109.1),
    "CF-CF-F": (50.0, 109.5),
    "CF-CF-CF": (58.35, 112.7),
    "CH-CF-F": (50.0, 110.7),
    "CF-CH-H": (37.5, 107.8),
    "CF-CH-OH": (50.0, 110.7),
    "H-CH-H": (33.0, 107.8),
    "H-CH-OH": (35.0, 110.7),
    "CH-OH-HO": (55.0, 109.5),
}
# V0..V4, f1..f4 (SI equation S4; even orders have a minus cosine).
TORSIONS = {
    "F-CF-O-CF": ((-5.81272, 0, 0, 1.73768, 6.03512), (0, -180, 62, -97)),
    "O-CF-O-CF": ((-16.50868, 7.73514, 3.26170, 3.57166, 7.46862), (15, -144, 66, -93)),
    "CF-CF-O-CF": ((0, 44.18576, 0, 8.48230, -9.74844), (-14, -180, -93, -265)),
    "O-CF-CF-F": ((0, 0, 0, 1.79164, 0), (0, -180, 0, -180)),
    "O-CF-CF-O": ((4.96924, 0, -1.91956, -0.72470, 0), (0, -180, 0, -180)),
    "O-CF-CF-CF": ((3.81496, 0, -1.73164, 1.73184, 0), (0, -193, 33, -180)),
    "F-CF-CF-F": ((0, -2.5, 0, 0.25, 0), (0, 0, 0, 0)),
    "CF-CF-CF-F": ((0, 0.3, 0, 0.4, 0), (0, 0, 0, 0)),
    "CH-CF-O-CF": ((4.44188, 15.61918, 0, 4.42638, -7.33734), (13, -180, 62, -276)),
    "O-CF-CH-H": ((0, 0, 1.20316, 1.71708, 0), (0, -166, 11, -180)),
    "O-CF-CH-OH": ((4.52328, 0, -1.92241, 0, 0), (0, -180, 0, -180)),
    "F-CF-CH-H": ((0, 0, 0, 0.314, 0), (0, 0, 0, 0)),
    "F-CF-CH-OH": ((0, 0, 0, 0.540, 0), (0, 0, 0, 0)),
    "CF-CH-OH-HO": ((0, 4.478, -2.175, 0, 0), (0, 0, 0, 0)),
    "H-CH-OH-HO": ((0, 0, 0, 0.476, 0), (0, 0, 0, 0)),
}


def fourier_terms(key):
    """LAMMPS sum K*(1+cos(n*phi-d)); n=0 gives V0/2 exactly."""
    v, phase = TORSIONS[key]
    return [(v[0] / 4, 0, 0)] + [
        (v[n] / 2, n, (phase[n - 1] + (180 if n % 2 == 0 else 0)) % 360)
        for n in range(1, 5)
    ]
