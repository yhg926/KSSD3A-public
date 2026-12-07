"""End-to-end native SNP interface on two deterministic artificial sequences."""
import csv
import io
import json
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
            assert x == pair(f,"-r",a,"--qraw","B.fq") == pair(f,"-r","A.fq","-q",b)
            assert x["route"] == "global" and x["snp_distance_status"] == "model_estimate"
            assert int(x["shared_global_contexts"]) == shared and int(x["verified_global_differences"]) == diffs
            assert math.isclose(float(x["estimated_snps"]),estimate,rel_tol=2e-14)
            assert math.isclose(float(x["effective_shared_ctx_est"])*float(x["snp_distance"]),estimate,rel_tol=2e-14)
            assert float(x["snp_identity_proxy"]) == 1-float(x["snp_distance"])
            assert pair("-r",a,"-q",a)["snp_distance"] == "0"
            ca,cb=[root/(n+"cache"+str(fold)) for n in "AB"]
            for name, target in zip("AB",(ca,cb)):
                run("sketch","--snp-cache",f,"-o",target,name+".fq")
            assert pair("-r",ca,"-q",cb)==x
            assert not (ca/"local").exists() and not (cb/"local").exists()
            # The cache never needs the original inputs, including on local/phase routes.
            for name in "AB":(root/(name+".fq")).rename(root/(name+".hidden"))
            def cache_pair(aa=ca,bb=cb):return pair("-r",aa,"-q",bb)
            assert cache_pair(cb,ca)==x and cache_pair(ca,ca)["snp_distance"]=="0"
            cr=ca/"sample.route.json";cm=ca/"snp-cache.tsv"
            orig,manifest=cr.read_bytes(),cm.read_bytes()
            policy=json.loads(orig);policy.update(candidate_local=1)
            cr.write_text(json.dumps(policy))
            cm.write_bytes(manifest.replace(b".route.json\t"+str(len(orig)).encode()+b"\n",
                b".route.json\t"+str(cr.stat().st_size).encode()+b"\n"))
            cb.chmod(0o555)
            try:checked=cache_pair()
            finally:cb.chmod(0o755)
            assert (ca/"local/manifest").is_file() and not (cb/"local").exists()
            assert checked["route"]=="local" and float(checked["estimated_snps"])==31
            assert checked==cache_pair(cb,ca) and cache_pair(ca,ca)["snp_distance"]=="0"
            assert (cb/"local/manifest").is_file()
            stamp=(cb/"local/sample.flanks").stat().st_mtime_ns
            assert cache_pair()==checked and (cb/"local/sample.flanks").stat().st_mtime_ns==stamp
            cr.write_bytes(orig);cm.write_bytes(manifest)
            probe_cache=cb/"sample.probe";before=probe_cache.read_bytes();altered=bytearray(before)
            for i,pos in enumerate(range(32,len(altered),12)):
                struct.pack_into("<I",altered,pos+8,4 if i%2 else 512)
            probe_cache.write_bytes(altered)
            ph=cache_pair();assert ph["route"]=="phase" and float(ph["estimated_snps"])==31
            assert ph["snp_distance_status"]=="phase_site_estimate" and ph==cache_pair(cb,ca)
            length=float(ph["effective_shared_ctx_est"])
            assert length>31 and abs(float(ph["snp_distance"])-31/length)<1e-12
            probe_cache.write_bytes(b"!")
            run("ani","--estimate-snps","-r",ca,"-q",cb,code=2)
            probe_cache.write_bytes(before)
            run("ani","--estimate-snps","-r",ca,"-q",b,code=64)
            run("ani","--estimate-snps","-f"+("4" if fold==0 else "0"),"-r",ca,"-q",cb,code=64)
            for name in "AB":(root/(name+".hidden")).rename(root/(name+".fq"))
            # Exercise each comparison route independently of the classifier.
            route = a/"snp-evidence/sample.route.json"
            original = route.read_bytes()
            forced, n = re.subn(rb'("candidate_local"\s*:\s*)0',rb'\g<1>1',original)
            assert n == 1
            route.write_bytes(forced)
            local = pair(*args)
            assert pair("-r",b,"-q",a)==local
            self_call=pair("-r",a,"-q",a)
            assert self_call["route"]=="local" and self_call["snp_distance"]=="0"
            if fold==0:
                # The count uses other evidence. Even absent/invalid local-site
                # evidence must not lose that count or manufacture 100% identity.
                flank=b/"snp-evidence/sample.flanks"
                original_flank=flank.read_bytes()
                for damaged,why in ((b"badMAGIC"+original_flank[8:],"local_site_count_failed"),
                                    (None,"no_comparable_agreeing_sites")):
                    if damaged is None:
                        damaged=bytearray(original_flank)
                        for offset in range(64,len(damaged),80):
                            damaged[offset+48:offset+64]=bytes(16)
                    flank.write_bytes(damaged)
                    changed=pair(*args)
                    assert changed["estimated_snps"]==local["estimated_snps"]
                    assert changed["snp_distance"]=="NA" and changed["snp_distance_status"]==why
                    assert changed["snp_identity_proxy"]=="NA"
                flank.write_bytes(original_flank)
            route.write_bytes(original)
            probe = b/"snp-evidence/sample.probe"
            original = probe.read_bytes()
            alternating = bytearray(original)
            for i, pos in enumerate(range(32,len(original),12)):
                struct.pack_into("<I",alternating,pos+8,4 if i%2 else 512)
            probe.write_bytes(alternating)
            phase = pair(*args)
            assert phase == pair(f,"-r","A.fq","-q",b)
            qa=root/("quickA"+str(fold))
            run("sketch","--snp-quick",f,"-o",qa,"A.fq")
            assert phase == pair("-r",qa,"-q",b) == ph
            probe.write_bytes(original)
            for label, result in (("local",local),("phase",phase)):
                assert result["route"] == label and float(result["estimated_snps"]) == 31
                assert result["snp_distance_status"]==label+"_site_estimate"
                length=float(result["effective_shared_ctx_est"])
                assert length>31 and math.isclose(float(result["snp_distance"]),31/length)
                assert float(result["snp_identity_proxy"]) == 1-31/length
            kp = b/"snp-evidence/sample.global.keys"
            words = list(struct.iter_unpack("<Q",kp.read_bytes()))
            kp.write_bytes(b"".join(struct.pack("<Q",(i<<20)|(v&0xfffff)) for i,(v,) in enumerate(words)))
            missing = pair(*args)
            assert missing["status"] == "no_shared_contexts" and missing["estimated_snps"] == "NA"
            assert missing["snp_identity_proxy"]=="NA"
            kp.write_bytes(b"!")
            run("ani","--estimate-snps",*args,code=2)
    print("PASS: both SNP folds, direct/saved/reversed/self, local, phase, disjoint and truncated evidence")


if __name__ == "__main__":
    main()
