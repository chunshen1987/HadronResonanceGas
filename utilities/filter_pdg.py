#!/usr/bin/env python3
"""
Filter a full particle table in iSS pdg format (e.g. SMASH or JAM) down
to the light-flavor hadrons used for the hadron resonance gas EoS.

The rule is:
  - keep the photon (PDG 22); the loader expects it as the first record
  - drop leptons (|PDG| = 11 ... 16)
  - drop K_L and K_S (130, 310), which some tables (JAM) list next to
    K0 and anti-K0; they are mixtures of those states and would count
    the neutral kaons twice
  - drop every hadron with a charm or bottom quark in its PDG code
    (open and hidden heavy flavor)
  - in the decays of kept hadrons, map K_L/K_S pairs to K0 anti-K0 and
    merge the channels that become identical; drop the channels that
    produce leptons (e.g. the dilepton decays of rho, omega and phi in
    the JAM table) and rescale the other branching ratios to keep their
    total
The record order of the input table is preserved.

Usage: python3 filter_pdg.py input_table output_table [chosen_particles]

If the matching iSS chosen_particles file is given, the script checks that
the kept species, with antibaryons added as the loader does, match it.

Examples:
  python3 utilities/filter_pdg.py ../iSS/iSS_tables/pdg-SMASH.dat \
      EOS/pdg-SMASH.dat ../iSS/iSS_tables/chosen_particles_SMASH.dat
  python3 utilities/filter_pdg.py ../iSS/iSS_tables/pdg-JAM.dat \
      EOS/pdg-JAM.dat ../iSS/iSS_tables/chosen_particles_JAM.dat
"""

import sys

LEPTONS = {11, 12, 13, 14, 15, 16}
K_L_K_S = {130, 310}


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
    if abs(pdg) in LEPTONS or pdg in K_L_K_S:
        return False
    return not has_heavy_quark(pdg)


def clean_channels(record):
    """rewrite the decay channels of a kept hadron:
      - a K_L/K_S pair (K_L K_L, K_S K_S or K_L K_S) becomes K0 anti-K0,
        the state it stands for, and identical channels are merged
      - channels with a lepton among the daughters are dropped, and the
        other branching ratios are rescaled to keep their total
    Unchanged records are returned as they are."""
    pdg, fields, block = record
    if abs(pdg) in LEPTONS or pdg == 22 or pdg in K_L_K_S:
        return record
    channels = []
    for line in block[1:]:
        c = line.split()
        n_part = int(c[1])
        daughters = [int(d) for d in c[3:3 + abs(n_part)]]
        channels.append([n_part, float(c[2]), daughters])
    changed = False
    # K_L / K_S pairs -> K0 anti-K0
    for ch in channels:
        neutral = [i for i, d in enumerate(ch[2]) if d in K_L_K_S]
        if not neutral:
            continue
        if len(neutral) != 2:
            sys.exit("Error: {} ({}) has a decay with {} K_L/K_S; only pairs "
                     "can be mapped to K0 anti-K0.".format(
                         pdg, fields[1], len(neutral)))
        ch[2][neutral[0]], ch[2][neutral[1]] = 311, -311
        changed = True
    if changed:
        merged = []
        for ch in channels:
            key = (ch[0], sorted(ch[2]))
            for m in merged:
                if (m[0], sorted(m[2])) == key:
                    m[1] += ch[1]
                    break
            else:
                merged.append(ch)
        channels = merged
    # lepton channels
    has_lepton = [any(abs(d) in LEPTONS for d in ch[2]) for ch in channels]
    if any(has_lepton):
        total = sum(ch[1] for ch in channels)
        kept_br = sum(ch[1] for ch, lep in zip(channels, has_lepton)
                      if not lep)
        print("  {} ({}): dropped {} lepton decay channel(s), branching "
              "ratio {:.3g}".format(pdg, fields[1], sum(has_lepton),
                                    total - kept_br))
        channels = [[ch[0], ch[1]*total/kept_br, ch[2]]
                    for ch, lep in zip(channels, has_lepton) if not lep]
        changed = True
    if not changed:
        return record
    if any(d in K_L_K_S for ch in channels for d in ch[2]):
        sys.exit("Error: K_L/K_S left in the decays of {}.".format(pdg))
    # replace the last header field (the channel count), keeping the
    # column width
    header = block[0].rstrip("\n")
    n_old = header.split()[-1]
    head = header[:len(header) - len(n_old)]
    width = len(n_old) + len(head) - len(head.rstrip())
    new_block = [head.rstrip() + str(len(channels)).rjust(width) + "\n"]
    for n_part, br, daughters in channels:
        daughters = daughters + [0]*(5 - len(daughters))
        new_block.append("{:9d}{:4d} {:.12f}".format(pdg, n_part, br)
                         + "".join("{:10d}".format(d) for d in daughters)
                         + "\n")
    new_fields = fields[:11] + [str(len(channels))]
    return (pdg, new_fields, new_block)


def main():
    if len(sys.argv) < 3:
        print(__doc__)
        sys.exit(1)
    input_file, output_file = sys.argv[1], sys.argv[2]

    records = read_table(input_file)
    kept = [clean_channels(r) for r in records if is_light_flavor(r[0])]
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
