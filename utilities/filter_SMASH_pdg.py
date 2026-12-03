#!/usr/bin/env python3
"""
Filter a SMASH particle table (iSS pdg format) down to the light-flavor
hadrons used for the hadron resonance gas EoS.

The rule is:
  - keep the photon (PDG 22); the loader expects it as the first record
  - drop leptons (|PDG| = 11 ... 16)
  - drop every hadron with a charm or bottom quark in its PDG code
    (open and hidden heavy flavor)
The record order of the input table is preserved.

Usage: python3 filter_SMASH_pdg.py input_table output_table [chosen_particles]

If the iSS file chosen_particles_SMASH.dat is given, the script checks that
the kept species, with antibaryons added as the loader does, match it.

Example:
  python3 utilities/filter_SMASH_pdg.py ../iSS/iSS_tables/pdg-SMASH.dat \
      EOS/pdg-SMASH.dat ../iSS/iSS_tables/chosen_particles_SMASH.dat
"""

import sys

LEPTONS = {11, 12, 13, 14, 15, 16}


def read_table(filename):
    """return a list of (pdg, header_fields, lines) for every record"""
    lines = [l for l in open(filename, encoding="utf-8") if l.strip()]
    records = []
    i = 0
    while i < len(lines):
        fields = lines[i].split()
        if len(fields) != 12:
            sys.exit("Error: {}: expected a 12-field particle record at "
                     "line {}: {!r}".format(filename, i + 1, lines[i]))
        n_decays = int(fields[11])
        records.append((int(fields[0]), fields, lines[i:i + 1 + n_decays]))
        i += 1 + n_decays
    return records


def has_heavy_quark(pdg):
    """True if the PDG code contains a charm (4) or bottom (5) quark"""
    digits = str(abs(pdg))
    # quark digits: n_q3 and n_q2 for mesons, plus n_q1 for baryons
    quark_digits = [int(d) for d in digits[-4:-1]]
    return any(q > 3 for q in quark_digits)


def is_light_flavor(pdg):
    if pdg == 22:
        return True
    if abs(pdg) in LEPTONS:
        return False
    return not has_heavy_quark(pdg)


def main():
    if len(sys.argv) < 3:
        print(__doc__)
        sys.exit(1)
    input_file, output_file = sys.argv[1], sys.argv[2]

    records = read_table(input_file)
    kept = [r for r in records if is_light_flavor(r[0])]
    if not kept or kept[0][0] != 22:
        sys.exit("Error: the photon (22) must be the first record.")

    # every decay daughter of a kept particle must also be kept
    kept_ids = {r[0] for r in kept}
    for pdg, fields, block in kept:
        for decay in block[1:]:
            for daughter in map(int, decay.split()[3:]):
                if (daughter != 0 and daughter not in kept_ids
                        and -daughter not in kept_ids):
                    sys.exit("Error: {} ({}) decays into the dropped "
                             "particle {}.".format(pdg, fields[1], daughter))

    with open(output_file, "w", encoding="utf-8") as f:
        for record in kept:
            f.writelines(record[2])

    # species after the loader adds antibaryons and removes the photon
    species = set()
    for pdg, fields, _ in kept:
        if pdg == 22:
            continue
        species.add(pdg)
        if int(fields[5]) == 1:
            species.add(-pdg)
    print("Kept {} of {} records: {} species with antibaryons, "
          "without the photon.".format(len(kept), len(records), len(species)))

    if len(sys.argv) > 3:
        chosen = {int(l.split()[0]) for l in open(sys.argv[3]) if l.strip()}
        extra = sorted(species - chosen)
        missing = sorted(chosen - species)
        if extra or missing:
            print("Warning: the species differ from {}.".format(sys.argv[3]))
            print("  only in the filtered table: {}".format(extra))
            print("  only in the chosen list: {}".format(missing))
        else:
            print("The species match {}.".format(sys.argv[3]))


if __name__ == "__main__":
    main()
