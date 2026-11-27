'''
To convert .cif files to .pdb
Created by Saksham Shrimali

commands
--> To generate output file {protein_id}.pdb in current folder
python cif_to_pdb.py {path to input file}/{protein_id}.cif

--> To generate output {protein_id}.pdb in specified output folder
python cif_to_pdb.py {path to input file}/{protein_id}.cif --output-folder {path to output folder} 

--> To generate output file wih specified or diferent name than cif file name in current folder
python cif_to_pdb.py {path to input file}/{protein_id}.cif --output {custom_name}.pdb 

--> To generate output file wih specified or diferent name than cif file name in {path to output folder} folder
python cif_to_pdb.py {path to input file}/{protein_id}.cif --output-folder {path to output folder} --output {custom_name}.pdb 

'''

import argparse
import gzip
import os
import re
import string
import sys

TOKEN = re.compile(r"'(.*?)'(?=\s|$)|\"(.*?)\"(?=\s|$)|(\S+)")
MISSING = ("?", ".")
def read_text(path):
    if path.lower().endswith(".gz"):
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
            return f.read()
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        return f.read()

def tokenize(text):
    toks = []
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        line = lines[i]
        if line.startswith(";"):
            parts = [line[1:]]
            i += 1
            while i < len(lines) and not lines[i].startswith(";"):
                parts.append(lines[i])
                i += 1
            toks.append(("q", "\n".join(parts)))
            i += 1
            continue
        for m in TOKEN.finditer(line):
            if m.group(1) is not None:
                toks.append(("q", m.group(1)))
            elif m.group(2) is not None:
                toks.append(("q", m.group(2)))
            else:
                t = m.group(3)
                if t.startswith("#"):
                    break
                toks.append(("b", t))
        i += 1
    return toks

def parse(toks):
    blocks = []
    cur = None
    i = 0
    n = len(toks)
    stops = ("loop_", "global_", "stop_")
    while i < n:
        kind, val = toks[i]
        low = val.lower()
        if kind == "b" and low.startswith("data_"):
            cur = {"items": {}, "loops": []}
            blocks.append(cur)
            i += 1
        elif cur is None:
            i += 1
        elif kind == "b" and low == "loop_":
            i += 1
            tags = []
            while i < n and toks[i][0] == "b" and toks[i][1].startswith("_"):
                tags.append(toks[i][1].lower())
                i += 1
            vals = []
            while i < n:
                k, v = toks[i]
                vl = v.lower()
                if k == "b" and (v.startswith("_") or vl in stops or vl.startswith("data_") or vl.startswith("save_")):
                    break
                vals.append(v)
                i += 1
            width = len(tags)
            rows = [vals[j:j + width] for j in range(0, len(vals) - width + 1, width)] if width else []
            cur["loops"].append((tags, rows))
        elif kind == "b" and val.startswith("_"):
            if i + 1 < n:
                cur["items"][low] = toks[i + 1][1]
            i += 2
        else:
            i += 1
    return blocks

def find_atoms(blocks):
    for b in blocks:
        for tags, rows in b["loops"]:
            if any(t.startswith("_atom_site.") for t in tags):
                return b, tags, rows
    for b in blocks:
        tags = [t for t in b["items"] if t.startswith("_atom_site.")]
        if tags:
            return b, tags, [[b["items"][t] for t in tags]]
    return None, None, None

def col(row, idx, *names):
    for name in names:
        j = idx.get(name)
        if j is not None and j < len(row):
            v = row[j]
            if v not in MISSING:
                return v
    return ""

def to_float(v, default):
    try:
        return float(v)
    except ValueError:
        return default

def to_int(v, default):
    try:
        return int(v)
    except ValueError:
        try:
            return int(float(v))
        except ValueError:
            return default

def build_chain_map(raw_chains):
    pool = list(string.ascii_uppercase + string.ascii_lowercase + string.digits)
    mapping = {}
    used = set(c for c in raw_chains if len(c) == 1)
    for c in raw_chains:
        if c in mapping:
            continue
        if len(c) == 1:
            mapping[c] = c
            continue
        free = [p for p in pool if p not in used]
        pick = free[0] if free else c[0]
        used.add(pick)
        mapping[c] = pick
    return mapping

def format_name(name, element):
    if len(name) >= 4:
        return name[:4]
    if len(element) == 1:
        return (" " + name).ljust(4)
    return name.ljust(4)

def cryst_line(items):
    keys = ["_cell.length_a", "_cell.length_b", "_cell.length_c", "_cell.angle_alpha", "_cell.angle_beta", "_cell.angle_gamma"]
    vals = []
    for k in keys:
        v = items.get(k)
        if v is None or v in MISSING:
            return None
        try:
            vals.append(float(re.sub(r"\(.*\)", "", v)))
        except ValueError:
            return None
    sg = items.get("_symmetry.space_group_name_h-m") or items.get("_space_group.name_h-m_alt") or items.get("_space_group.name_h-m") or "P 1"
    if sg in MISSING:
        sg = "P 1"
    z = to_int(items.get("_cell.z_pdb", "1"), 1)
    a, b, c, al, be, ga = vals
    return f"CRYST1{a:9.3f}{b:9.3f}{c:9.3f}{al:7.2f}{be:7.2f}{ga:7.2f} {sg:<11}{z:>4}"

def ter_line(serial, rec):
    res = rec[3]
    chain = rec[4]
    seq = rec[5]
    ic = rec[6]
    return f"TER   {serial % 100000:>5}      {res:>3} {chain}{seq:>4}{ic}"

def atom_line(serial, rec):
    grp, name, alt, res, chain, seq, ic, x, y, z, occ, b, el, chg = rec
    return f"{grp:<6}{serial % 100000:>5} {name}{alt}{res:>3} {chain}{seq:>4}{ic}   {x:8.3f}{y:8.3f}{z:8.3f}{occ:6.2f}{b:6.2f}          {el:>2}{chg:>2}"

def convert(src, dst):
    blocks = parse(tokenize(read_text(src)))
    block, tags, rows = find_atoms(blocks)
    if not rows:
        raise ValueError("no _atom_site records found in " + src)
    idx = {t: i for i, t in enumerate(tags)}
    raw_chains = []
    for row in rows:
        c = col(row, idx, "_atom_site.auth_asym_id", "_atom_site.label_asym_id") or "A"
        if c not in raw_chains:
            raw_chains.append(c)
    cmap = build_chain_map(raw_chains)
    models = {}
    order = []
    for row in rows:
        mk = col(row, idx, "_atom_site.pdbx_pdb_model_num") or "1"
        if mk not in models:
            models[mk] = []
            order.append(mk)
        grp = col(row, idx, "_atom_site.group_pdb").upper()
        grp = "HETATM" if grp == "HETATM" else "ATOM"
        el = col(row, idx, "_atom_site.type_symbol").upper()
        raw_name = col(row, idx, "_atom_site.auth_atom_id", "_atom_site.label_atom_id") or el
        name = format_name(raw_name, el)
        alt = col(row, idx, "_atom_site.label_alt_id")[:1] or " "
        res = (col(row, idx, "_atom_site.auth_comp_id", "_atom_site.label_comp_id") or "UNK")[:3]
        chain = cmap[col(row, idx, "_atom_site.auth_asym_id", "_atom_site.label_asym_id") or "A"]
        seq = to_int(col(row, idx, "_atom_site.auth_seq_id", "_atom_site.label_seq_id"), 0)
        if seq > 9999:
            seq = seq % 10000
        ic = col(row, idx, "_atom_site.pdbx_pdb_ins_code")[:1] or " "
        x = to_float(col(row, idx, "_atom_site.cartn_x"), 0.0)
        y = to_float(col(row, idx, "_atom_site.cartn_y"), 0.0)
        z = to_float(col(row, idx, "_atom_site.cartn_z"), 0.0)
        occ = to_float(col(row, idx, "_atom_site.occupancy"), 1.0)
        b = to_float(col(row, idx, "_atom_site.b_iso_or_equiv"), 0.0)
        c = to_int(col(row, idx, "_atom_site.pdbx_formal_charge"), 0)
        chg = f"{abs(c)}{'+' if c > 0 else '-'}" if c != 0 else ""
        models[mk].append((grp, name, alt, res, chain, seq, ic, x, y, z, occ, b, el[:2], chg))
    out = []
    cl = cryst_line(block["items"])
    if cl:
        out.append(cl)
    multi = len(order) > 1
    for n, mk in enumerate(order, 1):
        if multi:
            out.append(f"MODEL     {n:>4}")
        serial = 0
        prev = None
        for rec in models[mk]:
            if prev and prev[0] == "ATOM" and (rec[0] != "ATOM" or prev[4] != rec[4]):
                serial += 1
                out.append(ter_line(serial, prev))
            serial += 1
            out.append(atom_line(serial, rec))
            prev = rec
        if prev and prev[0] == "ATOM":
            serial += 1
            out.append(ter_line(serial, prev))
        if multi:
            out.append("ENDMDL")
    out.append("END")
    folder = os.path.dirname(dst)
    if folder:
        os.makedirs(folder, exist_ok=True)
    with open(dst, "w", encoding="ascii", errors="replace", newline="\n") as f:
        f.write("\n".join(out) + "\n")
    return len(order), sum(len(v) for v in models.values())

def resolve_output(src, output, folder):
    base = os.path.basename(src)
    if base.lower().endswith(".gz"):
        base = base[:-3]
    stem = os.path.splitext(base)[0]
    if output:
        name = output if os.path.splitext(output)[1] else output + ".pdb"
        if folder:
            return os.path.join(folder, name)
        return name
    name = stem + ".pdb"
    if folder:
        return os.path.join(folder, name)
    return os.path.join(os.path.dirname(os.path.abspath(src)), name)

def main():
    p = argparse.ArgumentParser(description="Convert mmCIF (.cif) files to PDB format")
    p.add_argument("input", help="path to input .cif or .cif.gz file")
    p.add_argument("--output", "-o", help="output file name, for example abc.pdb")
    p.add_argument("--output-folder", "-f", help="folder to write the output into")
    args = p.parse_args()
    if not os.path.isfile(args.input):
        print("error: input file not found: " + args.input, file=sys.stderr)
        sys.exit(1)
    dst = resolve_output(args.input, args.output, args.output_folder)
    try:
        n_models, n_atoms = convert(args.input, dst)
    except Exception as e:
        print("error: " + str(e), file=sys.stderr)
        sys.exit(1)
    print(f"{args.input} -> {dst} ({n_models} model(s), {n_atoms} atoms)")

if __name__ == "__main__":
    main()
