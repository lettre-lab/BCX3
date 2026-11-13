import sys
import csv

variant_file = sys.argv[1]
pvar_file = sys.argv[2]
output_file = sys.argv[3]

# ============================================================
# 1. Load the small variant list
# ============================================================

targets = []

with open(variant_file, "r") as f:
    reader = csv.DictReader(f, delimiter="\t")

    for row in reader:
        targets.append({
            "chr": "chr" + row["CHR"],
            "pos": int(row["POS"]),
            "rsID": row["rsID"],
            "effect_allele": row["EffectAllele"],
#            "weight": float(row["bNMF_ERYm_weight"]),
#            "weight": float(row["bNMF_ERYp_weight"]),
#            "weight": float(row["bNMF_INFL_weight"]),
#            "weight": float(row["bNMF_PLT1_weight"]),
            "weight": float(row["bNMF_PLT2_weight"]),
            "ref": row["REF"],
            "alt": row["ALT"],
        })


# Sort by chromosome, position, and REF
targets.sort(key=lambda x: (x["chr"], x["pos"], x["ref"]))

print(f"Loaded {len(targets)} target variants")

# ============================================================
# 2. Stream through PVAR
# ============================================================

target_i = 0
n_found = 0
n_mismatch = 0
n_not_found = 0

with open(pvar_file, "r") as pvar, \
     open(output_file, "w", newline="") as out:

    writer = csv.writer(out, delimiter="\t")

    writer.writerow([
        "#CHROM",
        "POS",
        "ID",
        "REF",
        "ALT",
        "rsID",
        "effect_allele",
        "weight",
        "target_ref",
        "target_alt",
        "weight_flip",
        "status"
    ])

    for line in pvar:

        # Skip PVAR header
        if line.startswith("#"):
            continue

        # No targets left
        if target_i >= len(targets):
            break

        fields = line.rstrip("\n").split("\t")

        chrom = fields[0]
        pos = int(fields[1])
        pvar_id = fields[2]
        ref = fields[3]
        alt = fields[4]

        target = targets[target_i]

        pvar_key = (chrom, pos, ref)
        target_key = (
            target["chr"],
            target["pos"],
            target["ref"]
        )

        # ----------------------------------------------------
        # PVAR is before target
        # ----------------------------------------------------

        if pvar_key < target_key:
            continue

        # ----------------------------------------------------
        # PVAR has passed target
        # ----------------------------------------------------

        if pvar_key > target_key:

            print(
                f"NOT FOUND: {target['rsID']} "
                f"{target['chr']}:{target['pos']} "
                f"REF={target['ref']}"
            )

            n_not_found += 1
            target_i += 1
            continue

        # ----------------------------------------------------
        # Same CHR/POS/REF
        # ----------------------------------------------------

        target_alt = target["alt"]
        pvar_alt_set = set(alt.split(","))
        target_alt_set = set(target_alt.split(","))

        # Check ALT
        if pvar_alt_set == target_alt_set:

            status = "MATCH"
            n_found += 1

        else:

            status = "ALLELE_MISMATCH"
            n_mismatch += 1

            print(
                f"ALLELE MISMATCH: {target['rsID']} "
                f"{chrom}:{pos} "
                f"REF={ref} "
                f"PVAR_ALT={alt} "
                f"TARGET_ALT={target_alt}"
            )

        # ----------------------------------------------------
        # Calculate weight_flip
        # ----------------------------------------------------

        effect_allele = target["effect_allele"]
        weight = target["weight"]

        if effect_allele == ref:
            weight_flip = weight
        elif effect_allele in pvar_alt_set:
            weight_flip = -weight
        else:
            weight_flip = 0

        # ----------------------------------------------------
        # Write output
        # ----------------------------------------------------

        writer.writerow([
            chrom,
            pos,
            pvar_id,
            ref,
            alt,
            target["rsID"],
            effect_allele,
            weight,
            target["ref"],
            target_alt,
            weight_flip,
            status
        ])

        target_i += 1

# ============================================================
# 3. Remaining targets were not found
# ============================================================

while target_i < len(targets):
    target = targets[target_i]
    n_not_found += 1
    target_i += 1

# ============================================================
# 4. Summary
# ============================================================

print()
print("================================")
print("Summary")
print("================================")
print(f"Targets loaded:    {len(targets)}")
print(f"Matches:           {n_found}")
print(f"Allele mismatches: {n_mismatch}")
print(f"Not found:         {n_not_found}")
print(f"Output:            {output_file}")

