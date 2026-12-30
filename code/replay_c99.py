#!/usr/bin/env python3
"""
Standalone zero-dependency replay wrapper for the strict-C99 certifier
(`code/cert_pt_robin.c`) of pt-robin-convex-global-reality.

Compiles at -O0 and -O2 with FMA disabled (-ffp-contract=off -mno-fma -mno-80387),
verifies byte-identical stdout, checks objdump FMA=0/hwsqrt=0/x87=0 and ldd libm=0,
and emits stdout.
"""
import os
import re
import subprocess
import sys

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
SRC_C = os.path.join(SCRIPT_DIR, "cert_pt_robin.c")
CFLAGS_BASE = [
    "-std=c99",
    "-Wall",
    "-Wextra",
    "-Werror",
    "-ffp-contract=off",
    "-frounding-math",
    "-fno-fast-math",
    "-mno-fma",
    "-mno-80387",
    "-fno-builtin",
    "-fno-math-errno",
]


X87_RE = re.compile(r"^(?:f(?!xsave|xrstor)[a-z0-9_.]*|wait)$")


def audit_mnemonics(mnemonics, label="binary"):
    """Verify non-empty disassembly and FMA=0, hwsqrt=0, x87=0 on extracted mnemonics."""
    if not mnemonics:
        raise SystemExit(f"objdump returned no disassembled instructions for {label}")
    fma_hits = [op for op in mnemonics if op.startswith(("vfmadd", "vfmsub", "vfnmadd", "vfnmsub", "fmadd", "fmsub"))]
    sqrt_hits = [op for op in mnemonics if "sqrt" in op]
    x87_hits = [op for op in mnemonics if X87_RE.match(op)]
    if fma_hits:
        raise SystemExit(f"forbidden FMA instructions: {fma_hits}")
    if sqrt_hits:
        raise SystemExit(f"forbidden hardware sqrt instructions: {sqrt_hits}")
    if x87_hits:
        raise SystemExit(f"forbidden x87 instructions: {x87_hits}")


def audit_selftest():
    """Verify under normal and -O modes that forbidden FMA, sqrt, and x87 mnemonics are rejected."""
    forbidden = [
        "vfmadd213sd", "vfmsub132sd", "sqrtsd", "vsqrtsd",
        "fsin", "fcos", "fildl", "fld", "fstp", "faddp", "fxch", "fwait", "wait",
        "fbld", "fbstp", "ftst", "fcmovb", "fcmovnbe",
    ]
    for op in forbidden:
        try:
            audit_mnemonics([op], f"selftest:{op}")
        except SystemExit:
            continue
        raise SystemExit(f"audit_mnemonics failed to reject forbidden mnemonic: {op}")
    try:
        audit_mnemonics([], "selftest:empty")
    except SystemExit:
        pass
    else:
        raise SystemExit("audit_mnemonics failed to reject empty disassembly")
    audit_mnemonics(["mov", "addsd", "mulsd", "subsd", "divsd", "ret"], "selftest:clean")


def audit_binary(out_bin):
    """Verify FMA=0, hwsqrt=0, x87=0 via objdump and zero direct/transitive libm via readelf/ldd."""
    obj = subprocess.run(["objdump", "-d", out_bin], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if obj.returncode != 0:
        raise SystemExit(f"objdump failed: {obj.stderr}")
    mnemonics = []
    for line in obj.stdout.splitlines():
        parts = line.split("\t")
        if len(parts) >= 3 and re.match(r"^\s*[0-9a-fA-F]+:", parts[0]):
            asm = parts[2].strip().split()
            if asm and asm[0] != "(bad)":
                mnemonics.append(asm[0].lower())
    audit_mnemonics(mnemonics, out_bin)
    relf = subprocess.run(["readelf", "-d", out_bin], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if relf.returncode != 0:
        raise SystemExit(f"readelf failed for {out_bin}: {relf.stderr}")
    if "libm." in relf.stdout:
        raise SystemExit(f"forbidden direct ELF libm dependency in {out_bin}")
    ldd = subprocess.run(["ldd", out_bin], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if ldd.returncode != 0:
        raise SystemExit(f"ldd failed for {out_bin}: {ldd.stderr}")
    if "libm." in ldd.stdout:
        raise SystemExit(f"forbidden libm linkage detected in {out_bin}")


def main():
    audit_selftest()
    if "--audit-self-test" in sys.argv[1:]:
        print("AUDIT_SELFTEST: PASS (18 forbidden mnemonics + empty disassembly rejected)")
        return 0
    bin_o0 = os.path.join(SCRIPT_DIR, ".cert_pt_robin_O0_tmp")
    bin_o2 = os.path.join(SCRIPT_DIR, ".cert_pt_robin_O2_tmp")
    try:
        for opt, out_bin in [("-O0", bin_o0), ("-O2", bin_o2)]:
            comp = subprocess.run(
                ["gcc"] + CFLAGS_BASE + [opt, "-o", out_bin, SRC_C],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
            )
            if comp.returncode != 0:
                sys.stderr.write(comp.stderr)
                raise SystemExit(f"gcc {opt} compilation failed (rc={comp.returncode})")
            audit_binary(out_bin)

        res_o0 = subprocess.run([bin_o0, "--self-test"], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        if res_o0.returncode != 0:
            sys.stderr.write(res_o0.stderr)
            raise SystemExit(f"certifier -O0 failed (rc={res_o0.returncode})")

        res_o2 = subprocess.run([bin_o2, "--self-test"], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        if res_o2.returncode != 0:
            sys.stderr.write(res_o2.stderr)
            raise SystemExit(f"certifier -O2 failed (rc={res_o2.returncode})")

        if res_o0.stdout != res_o2.stdout:
            raise SystemExit("parity failure: -O0 != -O2")
        if "Positive control: PASS" not in res_o2.stdout:
            raise SystemExit("missing unsabotaged control pass")
        if "Sabotage suite: 4/4 single-target mutants rejected." not in res_o2.stdout:
            raise SystemExit("missing sabotage mutant rejection")

        sys.stdout.write(res_o2.stdout)
        return 0
    finally:
        for p in (bin_o0, bin_o2):
            if os.path.exists(p):
                os.remove(p)


if __name__ == "__main__":
    raise SystemExit(main())
