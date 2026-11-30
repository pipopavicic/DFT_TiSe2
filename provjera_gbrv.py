"""Provjera mekog fonona u M na izvornim PAW geometrijama. Pokretanje iz DFT_TiSe2 na Srcu."""

import argparse
from contextlib import contextmanager
from datetime import datetime
import hashlib
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import monotonic
from urllib.request import urlopen

from filelock import FileLock, Timeout

PROJECT = Path.cwd().resolve()
os.environ["TISE2_PROJECT_DIR"] = str(PROJECT)
sys.path.insert(0, str(PROJECT))
import qe
from modovi import csv_out
from studija import read_json

GBRV = {
    "Ti": ("ti_pbe_v1.4.uspp.F.UPF", "747afa52fa17dc061e9eff72bcea534e81ffa5a4a5d33af3eb8fc9f1b3aee580"),
    "Se": ("se_pbe_v1.uspp.F.UPF", "fcb1fe6e9c54d43fd3537f1103b9003ba92975e80c0a0214b21d1bf4abb494c8"),
}
TRIALS = [(800, 40, 200), (1200, 40, 200), (1200, 50, 250), (1200, 40, 160)]
COLUMNS = ["T_K", "ecutwfc_Ry", "ecutrho_Ry", "GBRV_M_THz", "PAW_M_THz", "izvor_PAW",
           "GBRV_minus_PAW_THz", "SCF_min", "DFPT_M_min", "uzorkovani_scratch_MiB", "usporedni_nacin"]


def get_pseudos(folder):
    folder.mkdir(parents=True, exist_ok=True)
    for name, expected in GBRV.values():
        path = folder / name
        if path.is_file() and hashlib.sha256(path.read_bytes()).hexdigest() == expected:
            continue
        url = "https://www.physics.rutgers.edu/gbrv/" + name
        print(f"Preuzimam {name}", flush=True)
        with urlopen(url, timeout=45) as stream:
            data = stream.read()
        if hashlib.sha256(data).hexdigest() != expected:
            raise ValueError(f"Datoteka s {url} ne odgovara izvornom SHA-256.")
        part = path.with_suffix(".part")
        part.write_bytes(data)
        part.replace(path)


def reference(directory):
    direct = directory / "M_direktno.json"
    if direct.is_file():
        r = read_json(direct)
        if r["q_frac"] != [0.5, 0, 0] or len(r["nu_THz"]) != 9:
            raise ValueError(f"Provjeri M referencu u {direct}.")
        return float(min(r["nu_THz"])), "izravni M"
    return float(read_json(directory / "minimum.json")["nu_M_THz"]), "M iz disperzije"


def prepare(series, output):
    cfg = read_json(series / "postavke.json")
    pseudo = output / "pseudo"
    get_pseudos(pseudo)
    jobs = []
    for t, w, rho in TRIALS:
        parent = series / f"T{t:04d}K"
        g = read_json(parent / "relax_1x1" / "geometrija.json")
        if g["symbols"] != ["Ti", "Se", "Se"]:
            raise ValueError(f"{parent} nema očekivanu primitivnu strukturu TiSe2.")
        old, source = reference(parent / "fononi_1x1")
        c = dict(cfg, ecutwfc_Ry=w, ecutrho_Ry=rho)
        pw = qe.pw_input(g, c, t, output)
        # Radimo iz zasebne privremene mape, pa QE treba apsolutnu putanju do GBRV-a.
        pw, count = re.subn(r"pseudo_dir='(?:''|[^'])*'", lambda _: "pseudo_dir='" +
                            pseudo.as_posix().replace("'", "''") + "'", pw)
        if count != 1:
            raise ValueError("Nije pronađen jedinstven pseudo_dir u SCF ulazu.")
        for symbol, (new_name, _) in GBRV.items():
            old_name = qe.UPF[symbol][0]
            if pw.count(old_name) != 1:
                raise ValueError(f"Provjeri red za {symbol} u ATOMIC_SPECIES.")
            pw = pw.replace(old_name, new_name)
        ph = qe.ph_input(c, "pointM")
        if "reduce_io" not in ph.lower():
            ph = ph.replace("&INPUTPH\n", "&INPUTPH\n reduce_io=.true.,\n", 1)
        digest = hashlib.sha256((pw + ph + repr(GBRV)).encode()).hexdigest()[:12]
        case = output / f"T{t:04d}K_{w}_{rho}_{digest}"
        qe.atomic_text(case / "scf.in", pw)
        qe.atomic_text(case / "M.in", ph)
        jobs.append((t, w, rho, old, source, case))
    return jobs


def log(output, message):
    line = f"[{datetime.now().astimezone():%Y-%m-%d %H:%M:%S %Z}] {message}"
    with (output / "status.log").open("a", encoding="utf-8") as f:
        print(line, file=f)
    print(line, flush=True)


def run_step(binary, label, case, scratch, output):
    ranks = int(os.environ.get("TISE2_MPI_RANKS", "1"))
    threads = os.environ.get("TISE2_THREADS", "2")
    cmd = [binary, "-in", str(case / f"{label}.in")]
    if ranks > 1:
        cmd = [os.environ.get("MPIEXEC", "mpiexec"), "-n", str(ranks), *cmd]
    env = dict(os.environ, OMP_NUM_THREADS=threads, MKL_NUM_THREADS=threads, OPENBLAS_NUM_THREADS="1")
    dest = case / f"{label}.out"
    start = monotonic()
    largest = 0.0
    log(output, f"{case.name} / {label} počinje.")
    with dest.open("wb") as f, subprocess.Popen(cmd, cwd=scratch, stdout=f,
            stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL, env=env) as proc:
        try:
            while True:
                try:
                    rc = proc.wait(timeout=20 * 60)
                except subprocess.TimeoutExpired:
                    rc = None
                size = int(subprocess.check_output(["du", "-sk", str(scratch)]).split()[0]) / 1024
                largest = max(largest, size)
                minutes = (monotonic() - start) / 60
                log(output, f"{case.name} / {label} | {minutes:.1f} min | scratch {size:.0f} MiB")
                if rc is not None:
                    break
        except BaseException:
            proc.terminate()
            raise
    text = dest.read_text(errors="replace").lower()
    failures = ("error in routine", "convergence not achieved", "convergence not obtained",
                "no convergence has been achieved", "maximum cpu time exceeded")
    if rc or "job done." not in text or any(s in text for s in failures):
        raise RuntimeError(f"QE nije potvrdio završetak. Pogledaj {dest}")
    return minutes, largest


def minimum(matrix, expected_q):
    text = matrix.read_text(errors="replace").partition("Diagonalizing the dynamical matrix")[2]
    q = re.search(r"q\s*=\s*\(([^)]+)\)", text)
    if not q or len(q[1].split()) != 3 or any(abs(float(v) - w) > 1e-5
                                               for v, w in zip(q[1].split(), expected_q)):
        raise ValueError(f"Dinamička matrica ne odgovara traženoj točki M u {matrix}.")
    modes = re.findall(r"^\s*freq\s*\(\s*(\d+)\s*\)\s*=\s*(\S+)\s*\[THz\]", text, re.M)
    values = [float(v.lower().replace("d", "e")) for _, v in modes]
    if [int(i) for i, _ in modes] != list(range(1, 10)) or not all(map(math.isfinite, values)):
        raise ValueError(f"Nedostaju frekvencije u {matrix}.")
    return min(values)


def existing_qe():
    # Na Linuxu vidimo i samostalno pokrenut pw.x ili ph.x koji ne drži zaključavanje serije.
    for proc in Path("/proc").glob("[0-9]*"):
        try:
            if proc.stat().st_uid == os.getuid() and (proc / "comm").read_text().strip() in {"pw.x", "ph.x"}:
                return True
        except OSError:
            continue
    return False


def report(output, jobs):
    rows = []
    for t, w, rho, old, source, case in jobs:
        result = case / "rezultat.json"
        if result.is_file():
            a = read_json(result)
            nu = a["nu_M_THz"]
            rows.append([t, w, rho, nu, old, source, round(nu - old, 6),
                         a["SCF_min"], a["DFPT_M_min"], a["uzorkovani_scratch_MiB"],
                         a.get("usporedni_nacin", False)])
    csv_out(output / "usporedba.csv", COLUMNS, rows)
    return len(rows)


@contextmanager
def available(series, output, simultaneous):
    if simultaneous:
        log(output, "Dopušten istodobni rad s glavnom serijom. Proba koristi jednu CPU nit.")
        yield True
        return
    guard = FileLock(str(series / ".cijela_serija.lock"))
    try:
        guard.acquire(timeout=0)
    except Timeout:
        log(output, "Ulazi su spremni. Glavna serija radi. Ponovi istu ćeliju kad virtualka bude slobodna.")
        yield False
        return
    try:
        busy = existing_qe()
        if busy:
            log(output, "Ulazi su spremni. QE radi. Ponovi istu ćeliju kad virtualka bude slobodna.")
        yield not busy
    finally:
        guard.release()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--serija", type=Path, default=PROJECT / "racuni" / "k24_q6_17503ad3bf")
    parser.add_argument("--scratch", type=Path, default=Path("/tmp"))
    parser.add_argument("--pripremi", action="store_true", help="Samo pripremi ulaze i ispiši PAW reference.")
    parser.add_argument("--usporedno", action="store_true",
                        help="Dopusti probu uz već pokrenutu seriju, s jednom CPU niti.")
    args = parser.parse_args()
    if args.usporedno:
        os.environ["TISE2_MPI_RANKS"] = "1"
        os.environ["TISE2_THREADS"] = "1"
    series = args.serija.expanduser().resolve(strict=True)
    output = series / "provjera_gbrv"
    output.mkdir(exist_ok=True)
    with FileLock(str(output / ".provjera.lock"), timeout=0):
        jobs = prepare(series, output)
        for t, w, rho, old, source, _ in jobs:
            print(f"{t} K, GBRV {w}/{rho} Ry | PAW {old:+.4f} THz ({source})", flush=True)
        if report(output, jobs) == len(jobs) or args.pripremi:
            print(output / "usporedba.csv", flush=True)
            return
        with available(series, output, args.usporedno) as free:
            if not free:
                return
            for t, w, rho, old, _, case in jobs:
                result = case / "rezultat.json"
                if result.is_file():
                    continue
                with TemporaryDirectory(prefix="tise2-gbrv-", dir=args.scratch) as work:
                    scratch = Path(work)
                    (scratch / "tmp").mkdir()
                    scf_time, scf_disk = run_step(qe.executable("pw"), "scf", case, scratch, output)
                    ph_time, ph_disk = run_step(qe.executable("ph"), "M", case, scratch, output)
                    q = [float(x) for x in (case / "M.in").read_text().splitlines()[-1].split()]
                    nu = minimum(scratch / "pointM.dyn", q)
                    shutil.copyfile(scratch / "pointM.dyn", case / "pointM.dyn")
                    qe.save_json(result, {"nu_M_THz": nu, "SCF_min": round(scf_time, 3),
                                 "DFPT_M_min": round(ph_time, 3),
                                 "uzorkovani_scratch_MiB": round(max(scf_disk, ph_disk), 2),
                                 "usporedni_nacin": args.usporedno})
                report(output, jobs)
                log(output, f"{t} K, {w}/{rho} Ry | GBRV {nu:+.4f} THz | PAW {old:+.4f} THz")
        log(output, f"Gotovo. Tablica: {output / 'usporedba.csv'}")


if __name__ == "__main__":
    try:
        main()
    except Timeout:
        raise SystemExit("Ova GBRV provjera već se izvodi.")
