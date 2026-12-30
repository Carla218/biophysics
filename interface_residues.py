import argparse
from Bio.PDB import PDBList
from Bio.PDB.NeighborSearch import NeighborSearch
from Bio.PDB.PDBParser import PDBParser

# getting the arguments
parser = argparse.ArgumentParser(description="Interface residues within a distance between chains")
parser.add_argument("pdbid", help="PDB ID (example: 1RFA)")
parser.add_argument("distance", type=float, help="Distance to use as a maximum.")
args = parser.parse_args()
output = f"{args.pdbid}_interface.txt"

# getting the pdb file and the structure
pdbl = PDBList()
path = pdbl.retrieve_pdb_file(args.pdbid, pdir=".", file_format="pdb")
structure = PDBParser(QUIET=True).get_structure(args.pdbid, path)

# agafem els atoms per fer neighbour search
atoms = []
for res in structure[0].get_residues():
    if res.id[0] == " ":  # mirem que no sigui aigua (W) ni heteroatom (H)
        atoms.extend(res.get_atoms())

# distancies
nbsearch = NeighborSearch(atoms)
res_atdistance = nbsearch.search_all(args.distance, level="R")

finalsres = {}
for r1, r2 in res_atdistance:
    c1 = r1.get_parent().id
    c2 = r2.get_parent().id
    if c1 != c2:
        finalsres.setdefault(c1, set()).add(r1)
        finalsres.setdefault(c2, set()).add(r2)

# writing the output: one line per chain with all its residue numbers
with open(output, "w") as out:
    for chain_id in sorted(finalsres):
        orderedres = sorted(finalsres[chain_id], key=lambda r: (r.id[1], r.id[2]))
        numbers = [f"{r.id[1]}{r.id[2].strip()}" for r in orderedres]
        out.write(f"{chain_id}: {', '.join(numbers)}\n")
