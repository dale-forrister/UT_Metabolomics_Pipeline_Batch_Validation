#!/usr/bin/env python3
"""
make_iin_step.py
Writes an "Ion identity networking" batch step with a custom ion library, for the sweep tool's
step-replacement targets (iin_library in scripts/make_mzmine_sweep.R).

The step is copied from a template batch and only its ion library is replaced. Ions are written
as mzmine names, e.g. "[M+H]+", "[2M+Na]+", "[M-H+2Na]+", "[M-HCOOH+H]+", "[M+Ca]2+".
Building blocks and masses (charged species for ions, neutral masses for losses/additions):

Usage: python3 scripts/make_iin_step.py <template.mzbatch> <out.xml> "<library name>" "<ion>" ["<ion>" ...]
"""
import re, sys, uuid

PARTS = {  # name: (formula or None, charge, mass)
    "H": ("H", 1, 1.00727645209073), "Na": ("Na", 1, 22.98922070009073), "K": ("K", 1, 38.96315810009073),
    "NH4": ("H4N", 1, 18.03382554809073), "Ca": ("Ca", 2, 39.96149382018146), "e": (None, -1, 5.4857990927e-4),
    "Fe2": ("Fe", 2, 55.93384184018146), "Fe3": ("Fe", 3, 55.93329326027219),
    "H2O": ("H2O", 0, 18.010564684), "NH3": ("H3N", 0, 17.026549101), "CO": ("CO", 0, 27.994914619),
    "CO2": ("CO2", 0, 43.989829239), "HCOOH": ("CH2O2", 0, 46.005479303), "CH3OH": ("CH4O", 0, 32.026214748),
}
DISPLAY = {"Fe2": "Fe", "Fe3": "Fe"}


def parse(ion):
    m = re.fullmatch(r"\[(\d*)M(.*)\](\d*)([+-])", ion)
    if not m:
        sys.exit(f"cannot parse ion {ion}")
    n = int(m.group(1) or 1)
    parts = []
    for sign, k, name in re.findall(r"([+-])(\d*)([A-Za-z][A-Za-z0-9]*)", m.group(2)):
        k = int(k or 1) * (1 if sign == "+" else -1)
        if name == "Fe":  # Fe2+ unless the ion needs Fe3+ to reach its charge
            name = "Fe2"
        parts.append([name, k])
    z = int(m.group(3) or 1) * (1 if m.group(4) == "+" else -1)
    charge = sum(PARTS[p][1] * k for p, k in parts)
    if charge != z:  # e.g. [M-2H+Fe]+ and [M-H+Fe]2+ need Fe3+
        for p in parts:
            if p[0] == "Fe2":
                p[0] = "Fe3"
        charge = sum(PARTS[p][1] * k for p, k in parts)
    if charge != z:
        sys.exit(f"charge of {ion} does not add up ({charge} vs {z})")
    return n, parts


def library_xml(name, ions):
    parsed = [parse(i) for i in ions]
    used = sorted({p for _, ps in parsed for p, _ in ps}, key=list(PARTS).index)
    pid = {p: i for i, p in enumerate(used)}
    x = [f'            <ionLibrary id="{uuid.uuid4()}">', '                <origin kind="local"/>',
         f'                <name>{name}</name>', '                <parts>']
    for p in used:
        f, c, m = PARTS[p]
        fa = f' formula="{f}"' if f else ""
        x.append(f'                    <parts charge="{c}"{fa} id="{pid[p]}" mass="{m}" name="{DISPLAY.get(p, p)}"/>')
    x += ['                </parts>', '                <ionTypes>']
    for n, ps in parsed:
        x.append(f'                    <ionTypes molecules="{n}">')
        x += [f'                        <part count="{k}" id="{pid[p]}"/>' for p, k in ps]
        x.append('                    </ionTypes>')
    x += ['                </ionTypes>', '            </ionLibrary>']
    return "\n".join(x)


def main():
    template, out, name, *ions = sys.argv[1:]
    s = open(template).read()
    i = s.index('module_name="Ion identity networking"')
    a = s.rfind("<batchstep", 0, i)
    b = s.index("</batchstep>", i) + len("</batchstep>")
    step = s[a:b]
    la = step.index('<parameter libraryVersion="2" name="Ion library">')
    l1 = step.index("<ionLibrary", la)
    l1 = step.rfind("\n", 0, l1) + 1
    l2 = step.index("</ionLibrary>", l1) + len("</ionLibrary>")
    step = step[:l1] + library_xml(name, ions) + step[l2:]
    open(out, "w").write("    " + step + "\n")
    print(f"{out}: {len(ions)} ions")


if __name__ == "__main__":
    main()
