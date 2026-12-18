"""Isolated, restartable .47 jobs. All internal coordinates are 0-based half-open."""
import argparse
import csv
import os
import shutil
import subprocess
import tempfile
import time
from collections import deque
from dataclasses import dataclass
from pathlib import Path

GIB = 1 << 30
M = 1_000_000
HALO = 50_000
SIZES = (10*M, 5*M, M, 250_000)
SCRATCH = Path(os.environ["TMPDIR"])
TOOLS = ("TRASH", "TRF")
COMMAND = {
    "TRASH": ["Rscript", "--vanilla", str(Path(__file__).with_suffix(".R").resolve()),
              "window.fa", "--par", "1", "--randomseed", "47"],
    "TRF": ["/srv/zavitan/shared/TRF-mod/trf-mod", "-a", "2", "-b", "7", "-g", "7",
            "-A", "80", "-G", "10", "-s", "30", "-p", "500", "-l", "12", "window.fa"]
}
TEST = {"chr1B": 254170000, "chr2B": 596624000, "chr7B": 352350000}
FIELDS = ("case tool chrom level start0 end0 input_start0 input_end0 elapsed_s "
          "maxrss_KiB cgroup_peak_bytes exit status").split()


@dataclass(frozen=True)
class Reference:
    path: Path
    name: str
    begin: int
    end: int
    offset: int
    bases: int
    width: int

    def fetch(self, a, b):
        def pos(i):
            line, base = divmod(i - self.begin, self.bases)
            return self.offset + line*self.width + base
        with self.path.open("rb") as f:
            f.seek(pos(a))
            seq = b"".join(f.read(pos(b-1)+1-pos(a)).splitlines()).upper()
        if len(seq) != b-a or b">" in seq:
            raise ValueError(f"bad FASTA index for {self.name}:{a}-{b}")
        return seq


def references(stress):
    files = [Path("stress", c+".fa") for c in TEST] if stress else [Path("Zavitan_T2T_v2.chr.fa")]
    refs = {}
    for path in files:
        for line in Path(str(path)+".fai").read_text().splitlines():
            name, n, off, bases, width = line.split()[:5]
            start = TEST[name] if stress else 0
            if name in refs or int(n) < 1000:
                raise ValueError(line)
            refs[name] = Reference(path, name, start, start+int(n), int(off), int(bases), int(width))
    expected = set(TEST) if stress else {f"chr{i}{s}" for i in range(1, 8) for s in "AB"}
    if refs.keys() != expected:
        raise ValueError(f"unexpected chromosome set: {refs.keys()}")
    return refs


@dataclass(frozen=True)
class Job:
    case: str
    tool: str
    ref: Reference
    a: int
    b: int
    level: int

    @property
    def left(self):
        return max(self.ref.begin, self.a-HALO)

    @property
    def right(self):
        return min(self.ref.end, self.b+HALO)

    @property
    def key(self):
        return f"{self.case}.{self.tool}.{self.ref.name}.{self.a}-{self.b}"

    def children(self):
        level = self.level + 1
        size = min(SIZES[level], (self.b-self.a+1)//2)
        for a in range(self.a, self.b, size):
            yield Job(self.case, self.tool, self.ref, a, min(a+size, self.b), level)


def tiles(case, tool, ref, a, b, level=0):
    size = SIZES[level]
    while a < b:
        end = min(b, a+size)
        # The halo supplies enough context even for short terminal cores.
        yield Job(case, tool, ref, a, end, level)
        a = end


def group():
    root = Path("/sys/fs/cgroup"+Path("/proc/self/cgroup").read_text().strip().split("::")[1])
    if (root.name != "zavitan-tandem47.scope" or int((root/"memory.max").read_text()) > 144*GIB
            or int((root/"memory.swap.max").read_text()) != 0 or os.nice(0) < 10):
        raise RuntimeError("use tandem47_run.sh with delegated cgroup limits")
    manager = root/"manager"
    manager.mkdir()
    (manager/"cgroup.procs").write_text(str(os.getpid()))
    (root/"cgroup.subtree_control").write_text("+memory +cpu +pids")
    (manager/"memory.max").write_text("8G")
    print("scope", root, "CPU", (root/"cpu.max").read_text().strip(), "memory", (root/"memory.max").read_text().strip(), "swap 0")
    return root


def available():
    with open("/proc/meminfo") as f:
        return next(int(s.split()[1])*1024 for s in f if s.startswith("MemAvailable:"))


def cpu_ticks():
    result = {}
    with open("/proc/stat") as f:
        next(f)
        for line in f:
            if not line.startswith("cpu"):
                break
            cpu, *fields = line.split()
            ticks = list(map(int, fields[:8]))
            result[int(cpu[3:])] = sum(ticks), ticks[3]
    return result


class Running:
    def __init__(self, job, cpu, root):
        self.job = j = job
        self.cpu = cpu
        self.cg = cg = root/f"slot{cpu}"
        cg.mkdir()
        for name, value in (("memory.max", "4G"), ("memory.swap.max", "0"),
                            ("memory.oom.group", "1"), ("cpu.max", "100000 100000"),
                            ("pids.max", "48")):
            (cg/name).write_text(value)
        self.tmp = d = Path(tempfile.mkdtemp(prefix=j.key+".", dir=SCRATCH))
        seq = j.ref.fetch(j.left, j.right)
        with (d/"window.fa").open("wb") as f:
            f.write(b">"+j.ref.name.encode()+b"\n")
            for i in range(0, len(seq), 4096):
                f.write(seq[i:i+4096]+b"\n")

        def attach():
            (cg/"cgroup.procs").write_text(str(os.getpid()))
            os.sched_setaffinity(0, {cpu})

        self.start = time.monotonic()
        self.paused_at = None
        self.paused_s = 0
        self.reason = ""
        self.simulated = j.case == "split" and j.level == 0
        cmd = ["/bin/bash", "-c", "exit 139"] if self.simulated else COMMAND[j.tool]
        with (d/"log").open("wb") as log, (d/"calls.bed").open("wb") as bed:
            self.proc = subprocess.Popen(cmd, cwd=d, preexec_fn=attach, stderr=log,
                                         stdout=bed if j.tool == "TRF" else log,
                                         env=dict(os.environ, TMPDIR=str(d), TMP=str(d), TEMP=str(d)))
        print("start", j.key, "cpu", cpu, "pid", self.proc.pid)

    def stop(self, reason):
        self.reason = reason
        (self.cg/"cgroup.kill").write_text("1")

    def pause(self, freeze):
        (self.cg/"cgroup.freeze").write_text("1" if freeze else "0")
        now = time.monotonic()
        if freeze:
            self.paused_at = now
        else:
            self.paused_s += now - self.paused_at
            self.paused_at = None

    def collect(self, work, audit):
        j, d, cg = self.job, self.tmp, self.cg
        elapsed = time.monotonic()-self.start
        pid, status, usage = os.wait4(self.proc.pid, os.WNOHANG)
        if not pid:
            limit = 3600 if j.tool == "TRASH" else 900
            if not self.reason and self.paused_at is None and elapsed-self.paused_s > limit:
                self.stop("timeout")
            return None
        code = self.proc.returncode = os.waitstatus_to_exitcode(status)
        (cg/"cgroup.kill").write_text("1")
        while "populated 1" in (cg/"cgroup.events").read_text():
            time.sleep(0.05)
        peak = int((cg/"memory.peak").read_text())
        events = dict(line.split() for line in (cg/"memory.events").read_text().splitlines())
        cg.rmdir()
        reason = self.reason
        if not reason and code:
            reason = ("simulated_139" if self.simulated else "oom" if int(events["oom_kill"])
                      else "segfault" if code in (139, -11) else "error")
        if not reason and j.tool == "TRASH":
            log = (d/"log").read_bytes()
            if b"TRASH detector completed" not in log or b"Segmentation fault" in log:
                reason = "incomplete"
        if not reason:
            # Publish only fully written leaf directories; interrupted attempts are ignored.
            dest = work/j.key
            stage = Path(tempfile.mkdtemp(prefix=".leaf.", dir=work))
            if j.tool == "TRF":
                shutil.copyfile(d/"calls.bed", stage/"calls.bed")
            else:
                raw = d/"window.fa_out"
                for p in [*raw.glob("Regions_*.csv"), *(raw/"temp2").glob("Repeats_*.csv")]:
                    shutil.copyfile(p, stage/p.name)
            stage.rename(dest)
        else:
            shutil.copyfile(d/"log", work/(j.key+"."+reason+".log"))
        shutil.rmtree(d)
        audit.writerow([j.case, j.tool, j.ref.name, j.level, j.a, j.b, j.left, j.right,
                        round(elapsed, 2), usage.ru_maxrss, peak, code, reason or "ok"])
        print("finish", j.key, round(elapsed, 2), usage.ru_maxrss, reason or "ok")
        return reason or "ok"


def schedule(root, out, initial):
    work = out/"work"
    work.mkdir(parents=True, exist_ok=True)
    cpus = sorted(os.sched_getaffinity(0))
    total = os.cpu_count()
    limit = min(32, (int((root/"memory.max").read_text())//GIB - 8)//4)
    if limit < 1:
        raise RuntimeError("cgroup needs at least 12 GiB for the manager and one worker")
    ready, active, leaves, failed = deque(initial), [], [], []
    audit_path = out/"chunk_audit.tsv"
    prev, last = cpu_ticks(), 0
    with audit_path.open("a", buffering=1) as f:
        audit = csv.writer(f, delimiter="\t", lineterminator="\n")
        if not f.tell():
            audit.writerow(FIELDS)
        while ready or active:
            time.sleep(1)
            for run in active[:]:
                status = run.collect(work, audit)
                if status is None:
                    continue
                active.remove(run)
                j = run.job
                if status == "ok":
                    leaves.append(j)
                elif status == "pressure":
                    ready.append(j)
                elif j.level+1 < len(SIZES):
                    (work/(j.key+".split")).touch()
                    ready.extendleft(reversed(list(j.children())))
                else:
                    failed.append(j.key)
            current = cpu_ticks()
            idle_share = {c: (idle-prev[c][1])/max(1, ticks-prev[c][0])
                          for c, (ticks, idle) in current.items() if c in prev}
            idle = sum(idle_share.values())
            prev = current
            free = min(idle, total-os.getloadavg()[0])
            mem = available()
            if time.monotonic()-last > 60:
                print(time.strftime("%F %T"), "running", len(active), "queued", len(ready),
                      "ok", len(leaves), "avail_GiB", round(mem/GIB, 2), "idle", round(idle, 1),
                      "scope_peak_bytes", (root/"memory.peak").read_text().strip())
                last = time.monotonic()
            # Only our isolated job groups may be paused or reclaimed under load.
            if mem < 212*GIB and active:
                by_mem = lambda r: int((r.cg/"memory.current").read_text())
                for run in sorted(active, key=by_mem, reverse=True):
                    mem += by_mem(run)
                    run.stop("pressure")
                    if mem >= 216*GIB:
                        break
                continue
            frozen = [r for r in active if r.paused_at is not None]
            if idle < 63:
                for r in [x for x in active if x not in frozen][:int(65-idle)]:
                    r.pause(True)
                continue
            slots = min(3, int(free)-66)
            while slots > 0 and frozen:
                frozen.pop().pause(False)
                slots -= 1
            while ready and slots > 0 and len(active) < limit:
                j = ready[0]
                if (work/j.key).is_dir():
                    leaves.append(ready.popleft())
                    continue
                if (work/(j.key+".split")).exists():
                    ready.popleft()
                    ready.extendleft(reversed(list(j.children())))
                    continue
                # Even a simultaneous peak at every worker's 4 GiB cap must fit.
                if available() < (216+4*(len(active)+1))*GIB:
                    break
                unused = [c for c in cpus if c in idle_share and all(r.cpu != c for r in active)]
                if not unused:
                    break
                active.append(Running(ready.popleft(), max(unused, key=idle_share.get), root))
                slots -= 1
    if failed:
        raise RuntimeError(f"unresolved intervals, publication blocked: {failed}")
    return leaves


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--stress", action="store_true")
    args = parser.parse_args()
    root = group()
    out = Path("stress/run" if args.stress else "production")
    refs = references(args.stress)
    jobs = []
    for ref in refs.values():
        for template in tiles("whole", "TRASH", ref, ref.begin, ref.end):
            for tool in TOOLS:
                jobs.append(Job("whole", tool, ref, template.a, template.b, 0))
                if args.stress and (ref.name == "chr1B" or (ref.name == "chr2B" and tool == "TRF")):
                    jobs.append(Job("split", tool, ref, template.a, template.b, 0))
    leaves = schedule(root, out, jobs)
    from tandem47_merge import merge, long_seams
    seams = [j for case, ref, a, b in long_seams(out/"work", leaves, HALO)
             for j in tiles(case+"_seam", "TRF", ref, a, b)]
    rescue = schedule(root, out, seams) if seams else []
    for case in (["whole", "split"] if args.stress else ["whole"]):
        for tool in TOOLS:
            merge(out, case, tool, refs, [j for j in leaves if j.case == case and j.tool == tool],
                  [j for j in rescue if j.case == case+"_seam"])
    print("scope_peak_bytes", (root/"memory.peak").read_text().strip())
    (out/"complete").touch()


if __name__ == "__main__":
    main()
