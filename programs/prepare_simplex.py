#!/usr/bin/env python3
"""Build the vertex, edge and triangle records used by the cPD filtration."""
import argparse
import importlib.util
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("eq_file", type=Path)
    parser.add_argument("ts_file", type=Path)
    args = parser.parse_args()
    source = Path(__file__).with_name("MKPD_Ver2.0.py")
    spec = importlib.util.spec_from_file_location("frozen_mkpd", source)
    mkpd = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mkpd)

    energies = mkpd.read_energy_file(args.eq_file)
    reference = min(energies)
    vertices = mkpd.process_vertex_data(args.eq_file, mkpd.convert_energy_units(energies, reference))
    pairs, weights = mkpd.process_TS_blocks(args.ts_file, reference, skip_filename="skipped_TS.log")
    edges = mkpd.remove_duplicate_edges(mkpd.process_edge_data(pairs, weights))
    edges = mkpd.check_and_modify_TS_energy(vertices, edges)
    triangles = mkpd.process_triangle_data(edges, vertices)
    Path("simplex_data.txt").write_text(
        f"EQ_vertex_data:\n{vertices}\n\nmodified_TS_edge_data:\n{edges}\n\nTriangle_data:\n{triangles}\n"
    )


if __name__ == "__main__":
    main()
