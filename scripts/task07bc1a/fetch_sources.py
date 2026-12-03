"""Fetch public source into ignored scratch space and record immutable references."""

import argparse
import concurrent.futures
import hashlib
import json
from pathlib import Path
from urllib.error import HTTPError
from urllib.parse import urlencode
from urllib.request import Request, urlopen


KRATOS = "KratosMultiphysics/Kratos"
OPENSEES = "OpenSees/OpenSees"
REVISIONS = {
    "v10.4.3": (KRATOS, "96bad120e292818e24589cb5edc5a1237c89c550"),
    "v10.4.4": (KRATOS, "4f78f8a4a9dc3d92d5e1405ed3e7d10d05ec5b32"),
    "kratos-master": (KRATOS, "8bf80e7600d5ecfd625fa0b58722907a9de439da"),
    "opensees-master": (OPENSEES, "72bb3211fbb8acbae2dd7725c2bfcfbc9bf7bb42"),
}
STRUCT = "applications/StructuralMechanicsApplication/"
KRATOS_NAMES = {
    "mitc_thick_shell_element_3D4N", "base_shell_element",
    "shellq4_coordinate_transformation", "shellq4_corotational_coordinate_transformation",
    "thickness_integrated_isotropic_constitutive_law", "structural_mechanics_application",
    "structural_mechanics_static_scheme", "residualbased_incrementalupdate_static_scheme",
    "residualbased_newton_raphson_strategy", "residualbased_block_builder_and_solver", "scheme",
    "residual_criteria", "displacement_criteria", "convergence_criteria", "math_utils",
    "analysis_stage", "structural_mechanics_analysis",
}
OPENSEES_NAMES = {
    "ASDShellQ4", "ASDShellQ4Transformation", "ASDShellQ4CorotationalTransformation",
    "ASDShellQ4LocalCoordinateSystem", "ASDMath", "NewtonRaphson", "CTestNormUnbalance",
    "DisplacementControl", "LoadControl", "StaticAnalysis", "AnalysisModel", "Domain",
    "DOF_Group", "SP_Constraint", "PenaltySP_FE", "TransformationDOF_Group",
    "TransformationConstraintHandler", "PlainHandler", "LoadPattern", "Node", "Matrix",
    "ElasticMembranePlateSection", "MembranePlateFiberSection", "SectionForceDeformation",
}
LICENSE_DIRS = {"kratos", "applications/StructuralMechanicsApplication",
                "applications/ConstitutiveLawsApplication"}


def fetch(url):
    with urlopen(Request(url, headers={"User-Agent": "MITC4-source-audit"}), timeout=40) as response:
        return response.read()


def api(repo, suffix):
    base = f"https://api.github.com/repos/{repo}"
    return json.loads(fetch(f"{base}/{suffix}" if suffix else base))


def save(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def inventory(scratch, label, repo, commit):
    tree = api(repo, f"git/trees/{commit}?recursive=1")
    if tree["truncated"]:
        raise RuntimeError(f"Incomplete tree for {label}")
    names = KRATOS_NAMES if repo == KRATOS else OPENSEES_NAMES
    files = [entry for entry in tree["tree"] if entry["type"] == "blob" and (
        (Path(entry["path"]).stem in names and
         (repo == KRATOS or entry["path"].startswith("SRC/")) and
         Path(entry["path"]).suffix in {".cpp", ".h", ".hpp", ".py"}) or
        entry["path"].split("/")[0].upper().startswith(("LICENSE", "COPYRIGHT")) or
        (repo == KRATOS and Path(entry["path"]).name.lower() == "license.txt" and
         Path(entry["path"]).parent.as_posix() in LICENSE_DIRS) or
        (repo == OPENSEES and entry["path"].startswith("SRC/element/shell/ASD"))
    )]

    def download(entry):
        source = entry["path"]
        data = fetch(f"https://raw.githubusercontent.com/{repo}/{commit}/{source}")
        git_blob = hashlib.sha1(f"blob {len(data)}\0".encode() + data).hexdigest()
        if git_blob != entry["sha"]:
            raise RuntimeError(f"Git blob mismatch: {source}")
        path = scratch / label / source
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
        return {
            "path": source, "git_blob": git_blob,
            "sha256": hashlib.sha256(data).hexdigest(),
            "url": f"https://github.com/{repo}/blob/{commit}/{source}",
        }

    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:
        file_info = list(pool.map(download, files))
    return {
        "label": label, "repo": repo, "revision": commit,
        "commit_url": f"https://github.com/{repo}/commit/{commit}", "files": file_info,
    }


def history(scratch):
    queries = (
        "MITC4", '"enhanced assumed strain"', '"prescribed displacement"',
        '"nonlinear iteration" shell', '"enhanced residual"', '"static condensation" shell',
        '"drilling stabilization"', '"equivalent shear modulus"', '"enhanced stiffness"',
        'shell convergence', 'corotational shell', 'EAS shell',
    )
    results = {}
    for query in queries:
        encoded = urlencode({"q": f"repo:{KRATOS} {query}", "per_page": 12})
        try:
            data = json.loads(fetch(f"https://api.github.com/search/issues?{encoded}"))
            results[query] = [
                {key: item[key] for key in ("number", "title", "html_url", "state", "created_at",
                                             "closed_at", "pull_request") if key in item}
                for item in data["items"]
            ]
        except HTTPError as error:
            results[query] = {"status": "UNAVAILABLE", "http_status": error.code}
    save(scratch / "issue_search.json", results)
    mitc = STRUCT + "custom_elements/shell_elements/mitc_thick_shell_element_3D4N.cpp"
    params = urlencode({"path": mitc, "sha": REVISIONS["kratos-master"][1], "per_page": 35})
    save(scratch / "mitc_history.json", api(KRATOS, f"commits?{params}"))
    for number in (14964, 14457, 15031, 14455, 14462, 14284):
        endpoint = "pulls" if number in (14455, 14462, 14284) else "issues"
        save(scratch / f"kratos_{number}.json", api(KRATOS, f"{endpoint}/{number}"))
    for repo in (KRATOS, OPENSEES):
        data = api(repo, "")
        save(scratch / f"{repo.split('/')[1]}_repository.json",
             {key: data.get(key) for key in ("html_url", "default_branch", "license")})
    release = api(KRATOS, "releases/latest")
    save(scratch / "kratos_latest_release.json",
         {key: release[key] for key in ("tag_name", "published_at", "html_url")})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scratch", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--date", required=True, help="Local date of retrieval")
    args = parser.parse_args()
    items = [inventory(args.scratch, label, *revision) for label, revision in REVISIONS.items()]
    for item in items:
        item["retrieval_date"] = args.date
        item["commit_date"] = api(item["repo"], f"commits/{item['revision']}")["commit"]["committer"]["date"]
    save(args.out / "kratos_revision_inventory.json", items[:-1])
    save(args.out / "opensees_source_inventory.json", items[-1])
    history(args.scratch)


if __name__ == "__main__":
    main()
