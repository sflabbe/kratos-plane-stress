#!/usr/bin/env python3
"""Record Task 04 provenance: SHA-256 of every evidence file under
results/scientific_qualification/, the documented companion v1.1 hashes
(see docs/VERIFICATION_PLAN.md P2.5), the companion-availability limitation,
and the Crossref-verified bibliography used for the literature attribution.

Run from the repository root after the suite and plots:
  python3 scripts/record_scientific_provenance.py
"""
import hashlib
import json
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results" / "scientific_qualification"

COMPANION = {
    "archive": "radial_return_J2_v1.1(1).zip (owner-supplied, December 2026)",
    "availability": "NOT present in this working environment: the archive resides on the owner "
                    "network share \\\\192.168.50.62\\Backup\\weas\\kratos\\plane-stress\\, which is not "
                    "accessible from the agent sandbox. The companion scripts were therefore not rerun "
                    "byte-identically; the SHA-256 values below are the documented originals from "
                    "docs/VERIFICATION_PLAN.md rev 7 (P2.5) and are recorded as provenance only.",
    "documented_sha256": {
        "j2_verify.py": "257a4231596d737e9de276fd318a682cf659215db764ffdfa133b37acecc1517",
        "finite_strain_verify.py": "583c4094b5cc575ad126aca8ca7671b541eccee5f23fea310f81686b72dfc025",
    },
    "archived_results_quoted_from_plan_rev7": {
        "short_small_strain_campaign": "42/42 checks (independently rerun during roadmap rev 7, NumPy 2.3.5, SciPy 1.17.0, single OpenBLAS thread)",
        "finite_strain_campaign": "24/24 checks (independently rerun during roadmap rev 7)",
        "full_small_strain_campaign": "42/42 checks, archived in the ZIP, NOT independently rerun",
        "base_seed": 20260903,
        "note": "Python material-point checks, not Kratos tests; a passing Python campaign does not establish native C++ correctness.",
    },
}

BIBLIOGRAPHY = [
    {"key": "vantHof2023", "authors": "van 't Hof, C.; Huetink, H. J.; van Erkel, A. G.",
     "title": "Closed form radial return algorithm for plane stress elastic-plastic analyses",
     "journal": "International Journal for Numerical Methods in Engineering", "volume": "124",
     "issue": "9", "pages": "2122-2129", "year": "2023 (online 2022-12-11)",
     "doi": "10.1002/nme.7183", "verified": "Crossref API, " + str(date.today()),
     "note": "Eqs. (36)-(41) examined via the reconstructed direct algebraic route (39); the original PDF is not available in this environment (paywalled; not in local storage), so equation-level verification is limited to the published abstract (plane stress preserved by plane-stress trial stresses) and the archived single-step values. Assumptions for the reconstruction are stated in verification/scientific_reference.py."},
    {"key": "simoTaylor1986", "authors": "Simo, J. C.; Taylor, R. L.",
     "title": "A return mapping algorithm for plane stress elastoplasticity",
     "journal": "IJNME", "volume": "22", "issue": "3", "pages": "649-670", "year": "1986",
     "doi": "10.1002/nme.1620220310", "verified": "Crossref API, " + str(date.today())},
    {"key": "simoTaylor1985report", "authors": "Simo, J. C.; Taylor, R. L.",
     "title": "A Consistent Return Mapping Algorithm for Plane Stress Elastoplasticity, UCB/SESM-85/04",
     "journal": "UC Berkeley technical report", "year": "1985",
     "url": "https://escholarship.org/uc/item/9919000n", "verified": "eScholarship listing, " + str(date.today()),
     "note": "Equation numbering must be rechecked against the PDF before citation."},
    {"key": "simoTaylor1985cmame", "authors": "Simo, J. C.; Taylor, R. L.",
     "title": "Consistent tangent operators for rate-independent elastoplasticity",
     "journal": "CMAME", "volume": "48", "issue": "1", "pages": "101-118", "year": "1985",
     "doi": "10.1016/0045-7825(85)90070-2", "verified": "Crossref API, " + str(date.today())},
    {"key": "simoGovindjee1988", "authors": "Simo, J. C.; Govindjee, S.",
     "title": "Exact closed-form solution of the return mapping algorithm in plane stress elasto-viscoplasticity",
     "journal": "Engineering Computations", "volume": "5", "issue": "3", "pages": "254-258", "year": "1988",
     "doi": "10.1108/eb023744", "verified": "Crossref API, " + str(date.today())},
    {"key": "alfanoRosatiValoroso1998", "authors": "Alfano, G.; Rosati, L.; Valoroso, N.",
     "title": "A displacement-like finite element model for J2 elastoplasticity: variational formulation and finite-step solution",
     "journal": "CMAME", "volume": "155", "issue": "3-4", "pages": "325-358", "year": "1998",
     "doi": "10.1016/S0045-7825(97)00171-0", "verified": "Crossref API, " + str(date.today())},
    {"key": "alfanoRosati1998b", "authors": "Alfano, G.; Rosati, L.",
     "title": "A general approach to the evaluation of consistent tangent operators for rate-independent elastoplasticity",
     "journal": "CMAME", "volume": "167", "issue": "1-2", "pages": "75-89", "year": "1998",
     "doi": "10.1016/S0045-7825(98)00110-8", "verified": "Crossref API, " + str(date.today())},
    {"key": "alfanoRosatiValoroso1999", "authors": "Alfano, G.; Rosati, L.; Valoroso, N.",
     "title": "A tangent-secant approach to rate-independent elastoplasticity: formulations and computational issues",
     "journal": "CMAME", "volume": "179", "issue": "3-4", "pages": "379-405", "year": "1999",
     "doi": "10.1016/S0045-7825(99)00048-1", "verified": "Crossref API, " + str(date.today())},
    {"key": "alfanoDeAngelisRosati2001", "authors": "Alfano, G.; De Angelis, F.; Rosati, L.",
     "title": "General solution procedures in elasto/viscoplasticity",
     "journal": "CMAME", "volume": "190", "issue": "39", "pages": "5123-5147", "year": "2001",
     "doi": "10.1016/S0045-7825(00)00370-4", "verified": "Crossref API, " + str(date.today()),
     "note": "The exact 'Alfano, De Angelis and Rosati (1999)' ECCM item cited indirectly in the study notes could not be located in Crossref; nearest verified records are the 1998/1999/2001 items above. Remains cited indirectly."},
    {"key": "rittoCorreaCamotim2001", "authors": "Ritto-Corrêa, M.; Camotim, D.",
     "title": "Integration algorithm for J2 elastoplasticity under arbitrary mixed stress-strain control",
     "journal": "IJNME", "volume": "50", "issue": "5", "pages": "1213-1232", "year": "2001",
     "doi": "10.1002/1097-0207(20010220)50:5<1213::aid-nme74>3.0.co;2-a", "verified": "Crossref API, " + str(date.today())},
    {"key": "valorosoRosati2009a", "authors": "Valoroso, N.; Rosati, L.",
     "title": "Consistent derivation of the constitutive algorithm for plane stress isotropic plasticity. Part I: Theoretical formulation",
     "journal": "International Journal of Solids and Structures", "volume": "46", "issue": "1", "pages": "74-91", "year": "2009",
     "doi": "10.1016/j.ijsolstr.2008.08.012", "verified": "Crossref API, " + str(date.today())},
    {"key": "valorosoRosati2009b", "authors": "Valoroso, N.; Rosati, L.",
     "title": "Consistent derivation of the constitutive algorithm for plane stress isotropic plasticity. Part II: Computational issues",
     "journal": "International Journal of Solids and Structures", "volume": "46", "issue": "1", "pages": "92-124", "year": "2009",
     "doi": "10.1016/j.ijsolstr.2008.08.021", "verified": "Crossref API, " + str(date.today())},
    {"key": "deSouzaNeto2008", "authors": "de Souza Neto, E. A.; Perić, D.; Owen, D. R. J.",
     "title": "Computational Methods for Plasticity: Theory and Applications",
     "publisher": "Wiley", "year": "2008", "doi": "10.1002/9780470694626",
     "verified": "Crossref API, " + str(date.today()),
     "note": "Chapter 9 'Plane Stress Plasticity' (pp. 357-401) documents the established plane-stress treatment."},
    {"key": "simoMiehe1992", "authors": "Simo, J. C.; Miehe, C.",
     "title": "Associative coupled thermoplasticity at finite strains: formulation, numerical analysis and implementation",
     "journal": "CMAME", "volume": "98", "issue": "1", "pages": "41-104", "year": "1992",
     "doi": "10.1016/0045-7825(92)90170-O", "verified": "Crossref API, " + str(date.today()),
     "note": "Background for the deferred finite-strain track F01-F03."},
]


def sha256_lf(path):
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def main():
    files = {}
    for path in sorted(RES.rglob("*")):
        if path.is_file() and path.name != "provenance.json":
            files[path.relative_to(ROOT).as_posix()] = sha256_lf(path)
    metadata = json.loads((RES / "metadata.json").read_text(encoding="utf-8")) if (RES / "metadata.json").exists() else {}
    provenance = {
        "task": "04 scientific qualification provenance",
        "recorded": str(date.today()),
        "environment": {
            "kratos_version": metadata.get("kratos_version"),
            "kratos_pin": metadata.get("kratos_pin"),
            "python": metadata.get("python"),
            "platform": metadata.get("platform"),
        },
        "evidence_sha256_lf": files,
        "source_sha256_lf": {
            p: sha256_lf(ROOT / p) for p in (
                "verification/scientific_reference.py",
                "tests/test_scientific_qualification.py",
                "tests/test_projected_coverage_closure.py",
                "scripts/run_scientific_qualification.sh",
                "scripts/plot_scientific_qualification.py",
                "scripts/record_scientific_provenance.py",
            ) if (ROOT / p).exists()
        },
        "companion_v1_1": COMPANION,
        "bibliography_crossref_verified": BIBLIOGRAPHY,
        "reproduction": [
            "wsl bash scripts/run_scientific_qualification.sh   # 03b regression + 03b.1 (corrected flow angles) + Task 04 suite",
            "python3 scripts/plot_scientific_qualification.py    # SVG plots from results/scientific_qualification/*.csv",
            "python3 scripts/record_scientific_provenance.py     # this file",
        ],
    }
    (RES / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n", encoding="utf-8")
    print(f"recorded {len(files)} evidence files -> {RES / 'provenance.json'}")


if __name__ == "__main__":
    main()
