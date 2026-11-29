# -*- coding: utf-8 -*-
"""Launcher of the identification runs.

Builds one JSON configuration per MATLAB process and arm, starts independent MATLAB processes and waits
for them.  Every run sets its own seed, so results do not depend on the order of the runs or on the
process that executes them.

Before anything starts, every source file under code/ and every record bundle is hashed.  The launcher
writes the list (byte count, Adler-32 and SHA-256 per file) next to the configurations, and the driver
writes the table of a job only if the files it used are the listed ones.  The code hash in every row of a
run table is the first 16 hexadecimal digits of a SHA-256 over all of them.  Every job also carries a
digest of its settings (arm settings, configurations, bundle, seeds).

Usage:
  python r1_launch.py campaign  <n_processes> [arm_id ...]
  python r1_launch.py plan                       (print the arms and their numbers of runs, run nothing)

R1_SANDBOX_ROOT, if set, replaces the root folder.
"""
import hashlib
import json
import os
import subprocess
import sys
import time
import zlib
from pathlib import Path

ROOT = Path(os.environ.get("R1_SANDBOX_ROOT", Path(__file__).resolve().parents[1]))   # root of the repository (the folder that holds launch/)
CODE = ROOT / "code"
BUNDLES = ROOT / "bundles"
MATLAB = "matlab"                                                                       # MATLAB executable; give its full path if it is not on the search path

ANCHOR = 59294                                              # cell of the noise variants (N_*) and of the block variants (B_*)
ARCH6 = [59294, 59485, 59861, 60129, 60195, 60644]          # cells with the seeds 198001-198030 (seeds_for)
COMP5 = [59627, 59690, 60031, 60403, 60710]                 # cells with the seeds 300001-300030 (seeds_for)
CELLS = ARCH6 + COMP5
TEMPS = [("10C", 10), ("25C", 25), ("40C", 40)]

PANEL4 = ["Original_RDEx", "PA_RDEx_dynamic_blockrobust", "PA_RDEx_dynamic_hybrid_lsq", "lsqnonlin_reference"]
ALGS11 = PANEL4 + ["RDE", "L_SRTDE", "mLSHADE_LR", "JSO", "L_SHADE", "LSHADE_SPACMA", "PSO_basic"]
TRIO = ["Original_RDEx", "lsqnonlin_reference", "PA_RDEx_dynamic_blockrobust"]


def seeds_for(cell: int):
    start = 198001 if cell in ARCH6 else 300001
    return list(range(start, start + 30))


def source_manifest():
    """Build the file list and combined hash from all files in code/ and the record bundles listed in bundles/bundle_manifest.json.

    Every bundle is hashed again and compared with the SHA-256 stored in bundles/bundle_manifest.json.
    Returns (16-digit code hash, manifest dictionary)."""
    h = hashlib.sha256()
    code = []
    for p in sorted(CODE.rglob("*")):
        if p.is_file():
            rel = str(p.relative_to(CODE)).replace("\\", "/")
            data = p.read_bytes()
            h.update(rel.encode("utf-8"))
            h.update(data)
            code.append({"path": rel, "bytes": len(data), "adler32": zlib.adler32(data) & 0xFFFFFFFF,
                         "sha256": hashlib.sha256(data).hexdigest()})
    bundles = []
    for name, row in sorted(manifest().items()):
        data = (BUNDLES / name).read_bytes()
        digest = hashlib.sha256(data).hexdigest()
        if digest != row["bundle_sha256"]:
            raise SystemExit(f"bundle {name} does not match the SHA-256 in the manifest")
        h.update(name.encode("utf-8"))
        h.update(digest.encode("ascii"))
        bundles.append({"name": name, "bytes": len(data), "adler32": zlib.adler32(data) & 0xFFFFFFFF, "sha256": digest})
    chash = h.hexdigest()[:16]
    return chash, {"code_hash": chash, "code": code, "bundles": bundles}


def code_hash() -> str:
    return source_manifest()[0]


def public(job: dict) -> dict:
    return {k: v for k, v in job.items() if not k.startswith("_")}


def config_digest(cfg: dict, job: dict) -> str:
    """Digest of the settings of one job: every setting that can change a result."""
    payload = {"cfg": {k: cfg[k] for k in sorted(cfg) if k not in ("worker_id", "code_hash", "manifest", "jobs")},
               "job": {k: v for k, v in sorted(public(job).items()) if k != "config_digest"}}
    return hashlib.sha256(json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")).hexdigest()[:16]


def manifest():
    rows = json.loads((BUNDLES / "bundle_manifest.json").read_text(encoding="utf-8"))
    return {r["bundle"]: r for r in rows}


def bundle_name(cell: int, temp_label: str, exc: str = "1C", samp: str = "dec") -> str:
    return f"b_{cell}_{temp_label.lower()}_{exc}_{samp}.mat"


def make_jobs(cells, temps, exc="1C", samp="dec", mask=None, seeds=None):
    man = manifest()
    jobs = []
    for cell in cells:
        for tl, tc in temps:
            b = bundle_name(cell, tl, exc, samp)
            job = {"cell_id": cell, "temp_label": tl, "temp_c": tc, "bundle": b,
                   "seeds": seeds if seeds is not None else seeds_for(cell)}
            if mask is not None:
                key = "n_soc_ge_0p05" if abs(mask - 0.05) < 1e-12 else "n_soc_ge_0p10"
                job["n_mask_expected"] = man[b][key]
            job["_n"] = man[b]["n"]
            jobs.append(job)
    return jobs


def arm(arm_id, algorithms, jobs, **settings):
    cfg = {"arm_id": arm_id, "algorithms": algorithms}
    cfg.update(settings)
    return {"cfg": cfg, "jobs": jobs}


def campaign_arms():
    """The runs of the article: the reference pipeline (arm P) and the variants of the factor-toggle test."""
    T3 = TEMPS
    arms = []
    arms.append(arm("P", ALGS11, make_jobs(CELLS, T3)))
    arms.append(arm("A1_soft", PANEL4, make_jobs(CELLS, T3), constraint_mode="soft"))
    for tag, tau in (("A2_tau0p02", 0.02), ("A2_tau1", 1.0), ("A2_tau2", 2.0)):
        arms.append(arm(tag, PANEL4, make_jobs(CELLS, T3), tau_min=tau))
    arms.append(arm("A2_Rlb1e-6", PANEL4, make_jobs(CELLS, T3), R_branch_lb_log10=-6))
    arms.append(arm("A3_soc05", PANEL4, make_jobs(CELLS, T3, mask=0.05), mask_soc_min=0.05))
    arms.append(arm("A3_soc10", PANEL4, make_jobs(CELLS, [("40C", 40)], mask=0.10), mask_soc_min=0.10))
    arms.append(arm("A4_C3", PANEL4, make_jobs(CELLS, T3, exc="C3")))
    arms.append(arm("A5_raw", TRIO, make_jobs(CELLS, T3, samp="raw")))
    arms.append(arm("A6_fes6000", ["Original_RDEx"], make_jobs(CELLS, T3), max_fes=6000))
    arms.append(arm("M_1rc", TRIO, make_jobs(CELLS, T3), model="model_1rc"))
    arms.append(arm("M_3rc", TRIO, make_jobs(CELLS, T3), model="model_3rc"))
    for idx, (tag, kind, param) in enumerate((("N_gauss1mV", "gauss", 1e-3), ("N_gauss5mV", "gauss", 5e-3),
                                              ("N_quant1mV", "quant", 1e-3)), start=1):
        arms.append(arm(tag, PANEL4, make_jobs([ANCHOR], T3), noise_kind=kind, noise_param=param, noise_cond_idx=idx))
    T2 = [("25C", 25), ("40C", 40)]
    for tag, K, shift in (("B_K8m25", 8, -0.25), ("B_K8p25", 8, 0.25), ("B_K6", 6, 0.0), ("B_K10", 10, 0.0)):
        arms.append(arm(tag, ["PA_RDEx_dynamic_blockrobust"], make_jobs([ANCHOR], T2), block_K=K, block_shift_frac=shift))
    return arms


def run_cost(cfg, job, alg):
    """Rough relative cost of one run, used only to balance the processes."""
    evals = cfg.get("max_fes", 600)
    if alg == "lsqnonlin_reference":
        evals = min(evals, 170)
    scale = job["_n"] / 20000.0
    if cfg.get("objective_mode", "clean") == "archived":
        scale *= 2.5
    if cfg.get("model", "model_2rc") == "model_3rc":
        scale *= 1.5
    if cfg.get("model", "model_2rc") == "model_1rc":
        scale *= 0.5
    return evals * scale


def split_jobs(arms, n_workers):
    items = []
    for a in arms:
        for job in a["jobs"]:
            cost = sum(run_cost(a["cfg"], job, alg) for alg in a["cfg"]["algorithms"]) * len(job["seeds"])
            items.append((cost, a["cfg"]["arm_id"], job))
    items.sort(key=lambda z: -z[0])
    loads = [0.0] * n_workers
    assign = [dict() for _ in range(n_workers)]
    for cost, arm_id, job in items:
        w = loads.index(min(loads))
        loads[w] += cost
        assign[w].setdefault(arm_id, []).append(job)
    return assign, loads


def prepare(arms, n_workers, tag):
    """Hash sources and bundles, write the configurations of the processes and the list of files.

    The list names every source file, every bundle and every configuration file with its byte count
    and Adler-32, so that a process can check exactly what it is about to use.  Every digest of a
    job is recomputed from the configuration file as written."""
    chash, source_list = source_manifest()
    cfg_dir = ROOT / "launch" / "configs" / tag
    cfg_dir.mkdir(parents=True, exist_ok=True)
    assign, loads = split_jobs(arms, n_workers)
    arm_cfg = {a["cfg"]["arm_id"]: a["cfg"] for a in arms}
    config_list, workers = [], []
    for w in range(n_workers):
        if not assign[w]:
            continue
        cfg_paths = []
        # every process handles arm P first
        for arm_id, jobs in sorted(assign[w].items(), key=lambda kv: (kv[0] != "P", kv[0])):
            cfg = dict(arm_cfg[arm_id])
            cfg["worker_id"] = f"{tag}_w{w}"
            cfg["code_hash"] = chash
            cfg["manifest"] = "source_manifest.json"
            cfg["jobs"] = [dict(public(j), config_digest=config_digest(arm_cfg[arm_id], j)) for j in jobs]
            p = cfg_dir / f"w{w}__{arm_id}.json"
            data = json.dumps(cfg).encode("ascii")
            p.write_bytes(data)
            loaded = json.loads(p.read_bytes())                      # digests must follow from the file as written
            for j in loaded["jobs"]:
                if config_digest(loaded, j) != j["config_digest"]:
                    raise SystemExit(f"configuration digest of {p.name} does not follow from its content")
            config_list.append({"file": p.name, "bytes": len(data), "adler32": zlib.adler32(data) & 0xFFFFFFFF,
                                "sha256": hashlib.sha256(data).hexdigest()})
            cfg_paths.append(p.name)
        (cfg_dir / f"w{w}__list.txt").write_text("\n".join(cfg_paths), encoding="ascii")
        workers.append(w)
    source_list["configs"] = config_list
    (cfg_dir / "source_manifest.json").write_text(json.dumps(source_list), encoding="ascii")
    return chash, cfg_dir, workers, loads


def run_workers(tag, workers, chash="", loads=None):
    """Start one MATLAB process per prepared list of configurations and wait for all of them."""
    cfg_dir = ROOT / "launch" / "configs" / tag
    procs = []
    env_base = dict(os.environ)
    env_base["R1_ROOT"] = str(ROOT)
    for w in workers:
        env = dict(env_base)
        env["R1_CFG_DIR"] = str(cfg_dir)
        env["R1_CFG_LIST"] = f"w{w}__list.txt"
        cmd = [MATLAB, "-nojvm", "-batch",
               "addpath(fullfile(getenv('R1_ROOT'),'code')); "
               "L=strsplit(strtrim(fileread(fullfile(getenv('R1_CFG_DIR'),getenv('R1_CFG_LIST')))),newline); "
               "for q=1:numel(L), r1_driver(fullfile(getenv('R1_CFG_DIR'),strtrim(L{q}))); end; "
               "disp('R1 WORKER PROCESS DONE');"]
        log = open(cfg_dir / f"w{w}__stdout.log", "w")
        procs.append((w, subprocess.Popen(cmd, env=env, stdout=log, stderr=subprocess.STDOUT), log))
    rel = [round(x / max(loads), 2) for x in loads] if loads else []
    print(f"tag={tag} code_hash={chash} workers={len(procs)} relative_loads={rel}", flush=True)
    t0 = time.time()
    failed = 0
    for w, p, log in procs:
        rc = p.wait()
        log.close()
        tail = (cfg_dir / f"w{w}__stdout.log").read_text(errors="replace")[-300:]
        ok = rc == 0 and "R1 WORKER PROCESS DONE" in tail
        failed += 0 if ok else 1
        print(f"worker {w}: exit={rc} ok={ok} elapsed_min={(time.time() - t0) / 60:.1f}", flush=True)
        if not ok:
            print("   tail:", tail.replace("\n", " | "), flush=True)
    print(f"R1 LAUNCH FINISHED tag={tag} failed_workers={failed} elapsed_min={(time.time() - t0) / 60:.1f}", flush=True)
    return failed


def launch(arms, n_workers, tag):
    chash, _, workers, loads = prepare(arms, n_workers, tag)
    return run_workers(tag, workers, chash, loads)


def plan(arms):
    total = 0
    for a in arms:
        n = sum(len(j["seeds"]) for j in a["jobs"]) * len(a["cfg"]["algorithms"])
        total += n
        extra = {k: v for k, v in a["cfg"].items() if k not in ("arm_id", "algorithms")}
        print(f"{a['cfg']['arm_id']:12s} jobs={len(a['jobs']):3d} algs={len(a['cfg']['algorithms']):2d} runs={n:6d} {extra}")
    print(f"TOTAL runs={total}")


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "plan":
        plan(campaign_arms())
        sys.exit(0)
    nw = int(sys.argv[2])
    if mode == "campaign":
        wanted = set(sys.argv[3:])
        arms = [a for a in campaign_arms() if not wanted or a["cfg"]["arm_id"] in wanted]
        sys.exit(launch(arms, nw, "campaign"))
    raise SystemExit(f"unknown mode {mode}")
