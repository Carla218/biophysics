#!/usr/bin/env python

"""
    Initial setup a structure for Energy evaluation
"""
import sys
import argparse
import os

from Bio.PDB.PDBParser import PDBParser
from Bio.PDB.NACCESS import NACCESS_atomic
from forcefield import VdwParamset

parser = argparse.ArgumentParser(
    prog='structure_setup',
    description='basic structure setup'
)

parser.add_argument(
    '--naccess',
    action='store',
    dest='naccess_bin',
    default=os.path.dirname(os.path.abspath(__file__)) + '/soft/NACCESS/naccess',
    help='Vdw parameters'
)
parser.add_argument(
    '--vdw',
    action='store',
    dest='vdwprm_file',
    default=os.path.dirname(os.path.abspath(__file__)) + '/data/vdwprm',
    help='Vdw parameters'
)

parser.add_argument('pdbqt_file',help='Input PDBQT', type=open)

args = parser.parse_args()

print("PDBQT File:", args.pdbqt_file.name)
print("Parameters File:", args.vdwprm_file)

# loading VdW parameters
ff_params = VdwParamset(args.vdwprm_file)

parser = PDBParser(PERMISSIVE=1)
print('Parsing PDB', args.pdbqt_file.name)

# load structure from PDB file of PDB ifle handler
st = parser.get_structure('STR', args.pdbqt_file.name)

# We will use the xtra attribute in Bio.PDB.Atom to hold the new data
# Getting Charges and Atom type from PDBQT
params=[{}]

# Fix atom numbers when they do not start in 1
i = 1
for at in st.get_atoms():
    at.serial_number = i
    i += 1

for line in args.pdbqt_file:
    line = line.rstrip()
    # Skip TER records from PDBQT
    if line.find('TER') != -1:
        continue
    params.append({'charge': line[69:76], 'type': line[77:].replace(' ','')})

total_charge = 0.
for at in st.get_atoms():
    at.xtra['atom_type'] = params[at.serial_number]['type']
    at.xtra['charge'] = float(params[at.serial_number]['charge'])
    at.xtra['vdw'] = ff_params.at_types[at.xtra['atom_type']]
    total_charge += at.xtra['charge']
print(f'Total Charge: {total_charge:8.2f}')

# Calculating surfaces
# Srf goes to .xtra['EXP_NACCESS'] field
srf = NACCESS_atomic(st[0], naccess_binary=args.naccess_bin)

# Simple Example Test for atom fields. 
# Choose one atom from the PDB file. st[model][chain_id][res_number][atom_name]
print(vars(st[0]['A'][57]['N']))
print(vars(st[0]['A'][57]['N'].xtra['vdw']))

import math
import numpy as np
import matplotlib.pyplot as plt

# Energy functions
## Distance-dependent Mehler-Solmajer dielectric function for electrostatics
def mehler_solmajer_dielectric(r):
    return (86.9525 / (1.0 + 7.7839 * math.exp(-0.3153 * r))) - 8.5525

## Calculate pairwise electrostatic interaction energy
def calc_elec(atom1, atom2, r):
    q1 = atom1.xtra['charge']
    q2 = atom2.xtra['charge']
    if q1 == 0.0 or q2 == 0.0 or r == 0.0:
        return 0.0
    eps_r = mehler_solmajer_dielectric(r)
    return 332.16 * (q1 * q2) / (eps_r * r)

## Calculate pairwise Van der Waals interaction energy
def calc_vdw(atom1, atom2, r):
    p1 = atom1.xtra['vdw']
    p2 = atom2.xtra['vdw']
    if p1.eps == 0.0 or p2.eps == 0.0 or r == 0.0:
        return 0.0
    sig_ij = 0.5 * (p1.sig + p2.sig)
    eps_ij = math.sqrt(p1.eps * p2.eps)
    sr6 = (sig_ij / r) ** 6
    return 4.0 * eps_ij * (sr6 ** 2 - sr6)

## Compute solvation energy from atomic ASA and solvation parameters (fsrf)
def calc_solvation(atoms):
    g_solv = 0.0
    for at in atoms:
        sigma_solv = at.xtra['vdw'].fsrf
        asa = float(at.xtra.get('EXP_NACCESS', 0.0))
        g_solv += sigma_solv * asa
    return g_solv


# Total energy between chains A and B
## Compute total electrostatic and VdW interaction energies between two chains
def calc_pair_energies(chain1, chain2, cutoff=None):
    atoms1 = [a for a in chain1.get_atoms() if a.get_parent().id[0] == ' ']
    atoms2 = [a for a in chain2.get_atoms() if a.get_parent().id[0] == ' ']

    e_elec = 0.0
    e_vdw = 0.0

    for a1 in atoms1:
        c1 = a1.coord
        for a2 in atoms2:
            r = np.linalg.norm(c1 - a2.coord)
            if cutoff is not None and r > cutoff:
                continue
            e_elec += calc_elec(a1, a2, r)
            e_vdw += calc_vdw(a1, a2, r)

    return e_elec, e_vdw

chain_a = st[0]['A']
chain_b = st[0]['B']

e_elec_ab, e_vdw_ab = calc_pair_energies(chain_a, chain_b)
g_solv_ab = calc_solvation(list(chain_a.get_atoms()) + list(chain_b.get_atoms()))

## Compute atomic ASA and solvation energy for an isolated chain using NACCESS
def calc_solvation_from_file(pdbqt_file, orig_chain, naccess_bin):
    tmp_st = parser.get_structure('CHAIN_SOLO', pdbqt_file)
    NACCESS_atomic(tmp_st[0], naccess_binary=naccess_bin)

    g_solv = 0.0

    for orig_at, tmp_at in zip(orig_chain.get_atoms(), tmp_st.get_atoms()):
        sigma_solv = orig_at.xtra['vdw'].fsrf
        asa = float(tmp_at.xtra.get('EXP_NACCESS', 0.0))
        g_solv += sigma_solv * asa
    return g_solv


g_solv_a = calc_solvation_from_file('chainA.pdbqt', chain_a, args.naccess_bin)
g_solv_b = calc_solvation_from_file('chainB.pdbqt', chain_b, args.naccess_bin)

## Compute solvation energy change upon binding and sum all terms for total interaction energy
dg_solv = g_solv_ab - g_solv_a - g_solv_b
dg_total = e_elec_ab + e_vdw_ab + dg_solv

print(f"Total interaction energy between chains A and B of 2vgb")
print(f"E_elec (A-B): {e_elec_ab:10.2f} kcal/mol")
print(f"E_vdw  (A-B): {e_vdw_ab:10.2f} kcal/mol")
print(f"G_solv (A-B complex): {g_solv_ab:10.2f} kcal/mol")
print(f"G_solv (isolated A): {g_solv_a:10.2f} kcal/mol")
print(f"G_solv (isolated B): {g_solv_b:10.2f} kcal/mol")
print(f"Delta G_solv: {dg_solv:10.2f} kcal/mol")
print(f"----------------------------------------")
print(f"TOTAL DELTA G (A-B):  {dg_total:10.2f} kcal/mol")

# Load interface residue IDs for chains A and B from 2VGB_interface.txt
def load_interface_from_txt(filepath, chain_a, chain_b):
    iface_ids = {'A': set(), 'B': set()}

    with open(filepath, 'r') as f:
        for line in f:
            line = line.strip()
            if not line or ':' not in line:
                continue
            chain_id, nums_str = line.split(':', 1)
            chain_id = chain_id.strip()
            if chain_id in iface_ids:
                for token in nums_str.split(','):
                    token = token.strip()
                    if token.isdigit():
                        iface_ids[chain_id].add(int(token))

    iface_a = [r for r in chain_a.get_residues() if r.id[0] == ' ' and r.id[1] in iface_ids['A']]
    iface_b = [r for r in chain_b.get_residues() if r.id[0] == ' ' and r.id[1] in iface_ids['B']]
    return iface_a, iface_b

iface_a, iface_b = load_interface_from_txt('2VGB_interface.txt', chain_a, chain_b)

# Interface pair analysis
## Classify residue-residue interactions
charged_pos = {'LYS', 'ARG', 'HIP', 'HID', 'HIE'}
charged_neg = {'ASP', 'GLU'}
hydrophobic = {'ALA', 'VAL', 'LEU', 'ILE', 'MET', 'PHE', 'TRP', 'PRO'}

def classify_pair(r1_name, r2_name, e_elec, e_vdw):
    if (r1_name in charged_pos and r2_name in charged_neg) or (r1_name in charged_neg and r2_name in charged_pos):
        return "Salt bridge / Electrostatic"
    if e_elec < -1.0:
        return "Hydrogen bond / Polar"
    if r1_name in hydrophobic and r2_name in hydrophobic:
        return "Hydrophobic / VdW"
    if e_vdw < -1.0:
        return "Van der Waals / Packing"
    return "Mixed / Weak"

pair_results = []
res_energy_a = {}
res_energy_b = {}
e_elec_iface = 0.0
e_vdw_iface = 0.0

for r1 in iface_a:
    atoms1 = list(r1.get_atoms())
    label_a = f"A:{r1.get_resname()}{r1.id[1]}"
    res_energy_a[label_a] = 0.0

    for r2 in iface_b:
        atoms2 = list(r2.get_atoms())
        pair_elec = 0.0
        pair_vdw = 0.0
        for a1 in atoms1:
            x1, y1, z1 = a1.coord
            for a2 in atoms2:
                x2, y2, z2 = a2.coord
                dx, dy, dz = x1 - x2, y1 - y2, z1 - z2
                r = math.sqrt(dx * dx + dy * dy + dz * dz)
                pair_elec += calc_elec(a1, a2, r)
                pair_vdw += calc_vdw(a1, a2, r)

        pair_tot = pair_elec + pair_vdw
        e_elec_iface += pair_elec
        e_vdw_iface += pair_vdw

        label_b = f"B:{r2.get_resname()}{r2.id[1]}"
        res_energy_a[label_a] += pair_tot
        res_energy_b[label_b] = res_energy_b.get(label_b, 0.0) + pair_tot

        if abs(pair_tot) > 1.0:
            inter_type = classify_pair(r1.get_resname(), r2.get_resname(), pair_elec, pair_vdw)
            pair_results.append((label_a, label_b, pair_elec, pair_vdw, pair_tot, inter_type))

# Top 15 most relevant interface interaction pairs
pair_results.sort(key=lambda x: x[4])
print("TOP 15 interaction pairs (A-B)")
print(f"{'Res A':<10} {'Res B':<10} {'E_elec':>8} {'E_vdw':>8} {'Total':>8}   {'Type of interaction'}")
print("-" * 78)
for row in pair_results[:15]:
    print(f"{row[0]:<10} {row[1]:<10} {row[2]:8.2f} {row[3]:8.2f} {row[4]:8.2f}   {row[5]}")

# Global energies components
plt.figure(figsize=(7, 5))
labels = ['E_elec', 'E_vdw', 'ΔG_solv', 'ΔG_total']
values = [e_elec_ab, e_vdw_ab, dg_solv, dg_total]
colors = ['blue', 'red', 'green', 'yellow']
plt.bar(labels, values, color=colors)
plt.axhline(0, color='black', linewidth=0.8)
plt.ylabel('Energy (kcal/mol)')
plt.title('Energetic contributions in interface A-B (2VGB)')
for i, v in enumerate(values):
    plt.text(i, v + (3 if v >= 0 else -8), f"{v:.1f}", ha='center', fontweight='bold')
plt.tight_layout()
plt.savefig('energy_summary.png', dpi=150)

# Top 15 residues (hot-spots) residues in chain A
top_a = sorted(res_energy_a.items(), key=lambda x: x[1])[:15]
plt.figure(figsize=(9, 5))
plt.bar([x[0] for x in top_a], [x[1] for x in top_a], color='blue')
plt.xticks(rotation=45, ha='right')
plt.ylabel('Interaction energy with B (kcal/mol)')
plt.title('Top 15 residues (hot-spots) of chain A (interface 5.5 Å)')
plt.tight_layout()
plt.savefig('interface_hotspots.png', dpi=150)


# STEP 3: Alanine Scanning in silico
## Backbone and C-beta atoms retained when replacing a residue to alanine
ALA_KEEP_ATOMS = {'N', 'CA', 'C', 'O', 'H', 'HN', 'HA', 'CB', 'HB', 'HB1', 'HB2', 'HB3', '1HB', '2HB', '3HB'}

## Estimate ΔΔG of mutating a residue to alanine by removing side-chain atoms beyond C-beta
def calc_ala_scan_ddg(res, other_iface_atoms):
    if res.get_resname() in ('ALA', 'GLY'):
        return 0.0, 0.0, 0.0

    removed_atoms = [a for a in res.get_atoms() if a.get_name().strip() not in ALA_KEEP_ATOMS]
    if not removed_atoms:
        return 0.0, 0.0, 0.0

    lost_elec = 0.0
    lost_vdw = 0.0
    for a1 in removed_atoms:
        x1, y1, z1 = a1.coord
        for a2 in other_iface_atoms:
            x2, y2, z2 = a2.coord
            dx, dy, dz = x1 - x2, y1 - y2, z1 - z2
            r = math.sqrt(dx * dx + dy * dy + dz * dz)
            lost_elec += calc_elec(a1, a2, r)
            lost_vdw += calc_vdw(a1, a2, r)

    return -lost_elec, -lost_vdw, -(lost_elec + lost_vdw)

atoms_iface_a = [a for r in iface_a for a in r.get_atoms()]
atoms_iface_b = [a for r in iface_b for a in r.get_atoms()]

ala_results = []
ala_a, ala_b = {}, {}

for r in iface_a:
    de, dv, dt = calc_ala_scan_ddg(r, atoms_iface_b)
    label = f"A:{r.get_resname()}{r.id[1]}"
    ala_a[label] = dt
    ala_results.append((label, de, dv, dt))

for r in iface_b:
    de, dv, dt = calc_ala_scan_ddg(r, atoms_iface_a)
    label = f"B:{r.get_resname()}{r.id[1]}"
    ala_b[label] = dt
    ala_results.append((label, de, dv, dt))

# Top 15 hotspot residues from alanine scanning
ala_results.sort(key=lambda x: x[3], reverse=True)
print("TOP 15 Hot-spots")
print(f"{'Residue':<12} {'ΔΔE_elec':>10} {'ΔΔE_vdw':>10} {'ΔΔG_total':>10}")
print("-" * 46)
for row in ala_results[:15]:
    print(f"{row[0]:<12} {row[1]:10.2f} {row[2]:10.2f} {row[3]:10.2f}")

# Alanine scanning bar plots highlighting hot-spots above the ΔΔG threshold
def plot_ala_scan(data_dict, chain_label, filename, threshold=2.0):
    items = sorted(data_dict.items(), key=lambda x: x[1], reverse=True)
    plt.figure(figsize=(14, 5))
    colors = ['blue' if x[1] >= threshold else 'red' for x in items]
    plt.bar([x[0] for x in items], [x[1] for x in items], color=colors)
    plt.axhline(threshold, color='red', linestyle='--', linewidth=1, label=f'Hot-spot (≥ {threshold} kcal/mol)')
    plt.axhline(0, color='black', linewidth=0.8)
    plt.xticks(rotation=90, fontsize=7)
    plt.ylabel('ΔΔG (kcal/mol)')
    plt.title(f'Alanine Scanning in chain {chain_label} (2VGB)')
    plt.legend()
    plt.tight_layout()
    plt.savefig(filename, dpi=150)

plot_ala_scan(ala_a, 'A', 'ala_scan_A.png', threshold=2.0)
plot_ala_scan(ala_b, 'B', 'ala_scan_B.png', threshold=2.0)
