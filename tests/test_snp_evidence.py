"""End-to-end native SNP interface on two deterministic artificial sequences."""
import csv
import io
import math
import os
from pathlib import Path
import random
import re
import struct
import subprocess
import sys
import tempfile


def main():
    exe = Path(sys.argv[1]).resolve(strict=True)
    with tempfile.TemporaryDirectory(prefix="kssd-snp-test-") as tmp:
        root = Path(tmp)

        def run(*argv, code=0):
            p = subprocess.run([exe, *argv], cwd=root, text=True, capture_output=True,
                               timeout=90, env=dict(os.environ, TMPDIR=tmp, OMP_NUM_THREADS="1"))
            if p.returncode != code:
                raise ValueError((argv, p.returncode, p.stderr[-1200:]))
            return p.stdout

        def pair(*argv):
            result, = csv.DictReader(io.StringIO(run("ani", "--estimate-snps", *argv)), delimiter="\t")
            return result

        bases = "ACGT"
        template = "".join(random.Random(8731).choices(bases, k=24000))
        alt = list(template)
        for i in range(1700, 22701, 700):
            alt[i] = bases[(bases.index(alt[i]) + 1) % 4]
        for name, genome, seed in (("A", template, 1), ("B", "".join(alt), 2)):
            rng = random.Random(seed)
            with (root/(name+".fq")).open("w") as out:
                for i in range(len(genome)//5):
                    j = rng.randrange(len(genome)-239)
                    out.write(f"@{i}\n{genome[j:j+240]}\n+\n{'I'*240}\n")
        for fold, shared, diffs, estimate in ((4, 1441, 12, 20.971187311610365),
                                               (0, 23019, 310, 32.968206721743989)):
            f = f"-f{fold}"
            a,b = [root/(n+str(fold)) for n in "AB"]
            for name, target in zip("AB",(a,b)):
                run("sketch","--snp-evidence",f,"-o",target,name+".fq")
            args = ["-r",a,"-q",b]
            x = pair(*args)
            assert x == pair(f,"-r","A.fq","--qraw","B.fq") == pair("-r",b,"-q",a)
            assert x["route"] == "global" and x["snp_distance_status"] == "model_estimate"
            assert int(x["shared_global_contexts"]) == shared and int(x["verified_global_differences"]) == diffs
            assert math.isclose(float(x["estimated_snps"]),estimate,rel_tol=2e-14)
            assert math.isclose(float(x["effective_shared_ctx_est"])*float(x["snp_distance"]),estimate,rel_tol=2e-14)
            assert pair("-r",a,"-q",a)["snp_distance"] == "0"
            # Exercise each comparison route independently of the classifier.
            route = a/"snp-evidence/sample.route.json"
            original = route.read_bytes()
            forced, n = re.subn(rb'("candidate_local"\s*:\s*)0',rb'\g<1>1',original)
            assert n == 1
            route.write_bytes(forced)
            local = pair(*args)
            route.write_bytes(original)
            probe = b/"snp-evidence/sample.probe"
            original = probe.read_bytes()
            alternating = bytearray(original)
            for i, pos in enumerate(range(32,len(original),12)):
                struct.pack_into("<I",alternating,pos+8,4 if i%2 else 512)
            probe.write_bytes(alternating)
            phase = pair(*args)
            probe.write_bytes(original)
            for label, result in (("local",local),("phase",phase)):
                assert result["route"] == label and float(result["estimated_snps"]) == 31
                assert result["snp_distance_status"] == "no_matched_length_for_route"
                assert result["snp_distance"] == result["effective_shared_ctx_est"] == "NA"
            kp = b/"snp-evidence/sample.global.keys"
            words = list(struct.iter_unpack("<Q",kp.read_bytes()))
            kp.write_bytes(b"".join(struct.pack("<Q",(i<<20)|(v&0xfffff)) for i,(v,) in enumerate(words)))
            missing = pair(*args)
            assert missing["status"] == "no_shared_contexts" and missing["estimated_snps"] == "NA"
            kp.write_bytes(b"!")
            run("ani","--estimate-snps",*args,code=2)
    print("PASS: both SNP folds, direct/saved/reversed/self, local, phase, disjoint and truncated evidence")


if __name__ == "__main__":
    main()
