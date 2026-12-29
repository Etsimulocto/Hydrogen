"""Spin and magnetism for each element: writes data/element_spin.csv. Needs pip install mendeleev (its tables name IUPAC, NUBASE and the usual nuclear moment compilations as sources).
Magnetic strength = g x spin, in nuclear magnetons. Turning rate = g x 7.62259 MHz in a field of 1 tesla.
stops_being_a_magnet_K is typed from general knowledge, rounded, for the four elements that are ordinary magnets near room temperature or above."""
import csv, os
from fractions import Fraction
from mendeleev import element
from mendeleev.fetch import fetch_table
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data"); CURIE = {26: 1043, 27: 1390, 28: 627, 64: 293}
iso = fetch_table("isotopes"); iso = iso[(iso.abundance > 0) & iso.spin.notna()]; el = fetch_table("elements").set_index("atomic_number")
with open(os.path.join(OUT, "element_spin.csv"), "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, lineterminator="\n"); w.writerow("z,unpaired_electrons_lone_atom,natural_forms,forms_with_spin,polarizability_au,polarizability_unc,stops_being_a_magnet_K".split(","))
    for z in range(1, 119):
        q = iso[iso.atomic_number == z].sort_values("abundance", ascending=False); s = []
        for r in q.itertuples():
            j = Fraction(str(r.spin))
            if j and r.g_factor == r.g_factor: s.append(f"{int(r.mass_number)}|{r.abundance:g}|{j}|{r.g_factor*float(j):.4g}|{abs(r.g_factor)*7.62259:.4g}")
        w.writerow([z, element(z).ec.unpaired_electrons(), len(q), ";".join(s), f"{el.dipole_polarizability[z]:g}", f"{el.dipole_polarizability_unc[z]:g}", CURIE.get(z, "")])
