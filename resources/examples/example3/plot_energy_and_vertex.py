"""Plot the events of CC_MARLEY_CCM.py: the interaction points and the neutrino energies.

The script reads output/CCM_MARLEY.parquet, which CC_MARLEY_CCM.py writes, and
saves two figures to output/: the interaction points in three dimensions and
the weighted spectrum of the neutrino energy. Lengths are in meters relative
to the detector center, and energies in GeV.

Run: python plot_energy_and_vertex.py
"""

import awkward as ak
import matplotlib.pyplot as plt
import numpy as np

EVENTS = "output/CCM_MARLEY.parquet"
BINS = 100


def main():
    # 1. Read the primary vertex of each event: index 0 of each list.
    events = ak.from_parquet(EVENTS)
    vertices = np.array(ak.to_list(events["vertex"][:, 0]))             # m
    energies = np.array(ak.to_list(events["primary_momentum"][:, 0, 0]))  # GeV
    weights = np.array(ak.to_list(events["event_weight"]))

    # 2. The interaction points in the detector.
    figure = plt.figure()
    axes = figure.add_subplot(111, projection="3d")
    axes.scatter(vertices[:, 0], vertices[:, 1], vertices[:, 2], marker=".")
    axes.set_xlabel("x [m]")
    axes.set_ylabel("y [m]")
    axes.set_zlabel("z [m]")
    axes.set_title("Interaction points")
    figure.savefig("output/interaction_vertices_3d.png")

    # 3. The neutrino energy, weighted by the physical rate.
    figure, axes = plt.subplots()
    axes.hist(energies, bins=BINS, weights=weights)
    axes.set_xlabel("Neutrino energy [GeV]")
    axes.set_ylabel("Weighted events per bin")
    axes.set_title("%d events" % len(energies))
    figure.savefig("output/primary_energy_distribution.png")


if __name__ == "__main__":
    main()
