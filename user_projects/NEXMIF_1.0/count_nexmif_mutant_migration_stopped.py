#!/usr/bin/env python3
"""Report nexmif_mutant CP percentages and distances to pia for mutant and WT."""

import argparse
import numpy as np
import xml.etree.ElementTree as ET
from pathlib import Path

try:
    from scipy.io import loadmat
except ModuleNotFoundError as error:
    raise SystemExit(
        "This script requires SciPy. Install it with: python3 -m pip install scipy"
    ) from error


SNAPSHOTS = (
    ("E17", 9400.0, "cp"),
    ("P0", 13000.0, "cp"),
    ("P4", 18700.0, "distance"),
    ("P14", 33100.0, "distance"),
)
CELL_TYPE_NAME = "nexmif_mutant"
PIA_TYPE_NAME = "pial"


def find_nearest_snapshot(zones_dir, target_time):
    snapshots = []
    for xml_path in sorted(zones_dir.glob("output*.xml")):
        root = ET.parse(xml_path).getroot()
        time_element = root.find(".//current_time")
        if time_element is not None and time_element.text:
            snapshots.append((float(time_element.text), xml_path))

    if not snapshots:
        raise SystemExit(f"No zones snapshots with current_time found in {zones_dir}")

    snapshot_time, xml_path = min(
        snapshots, key=lambda snapshot: abs(snapshot[0] - target_time)
    )
    root = ET.parse(xml_path).getroot()
    return xml_path, root, snapshot_time


def average_distance_to_pia(cells, labels, mutant_mask, pial_mask):
    """Return mean distance from each mutant center to its nearest pia-cell surface."""
    if not mutant_mask.any() or not pial_mask.any():
        return None

    position_index = labels["position"]
    radius_index = labels["radius"]
    mutant_positions = cells[position_index:position_index + 2, mutant_mask].T
    pia_positions = cells[position_index:position_index + 2, pial_mask].T
    pia_radii = cells[radius_index, pial_mask]

    center_distances = np.linalg.norm(
        mutant_positions[:, np.newaxis, :] - pia_positions[np.newaxis, :, :],
        axis=2,
    )
    distances_to_pia_surface = np.maximum(center_distances - pia_radii, 0.0)
    return float(distances_to_pia_surface.min(axis=1).mean())


def calculate_metric(xml_path, root, metric):
    cell_types = root.findall(".//cell_types/type")
    mutant_type = next(
        (cell_type for cell_type in cell_types
         if (cell_type.text or "").strip() == CELL_TYPE_NAME),
        None,
    )
    if mutant_type is None:
        raise SystemExit(f"{CELL_TYPE_NAME!r} is not listed in {xml_path}")
    pial_type = next(
        (cell_type for cell_type in cell_types
         if (cell_type.text or "").strip() == PIA_TYPE_NAME),
        None,
    )
    if pial_type is None:
        raise SystemExit(f"{PIA_TYPE_NAME!r} is not listed in {xml_path}")

    simplified_data = root.find(".//simplified_data")
    if simplified_data is None:
        raise SystemExit(f"No simplified cell data metadata found in {xml_path}")

    labels = {
        (label.text or "").strip(): int(label.attrib["index"])
        for label in simplified_data.findall(".//labels/label")
    }
    required_labels = ["cell_type"]
    if metric == "cp":
        required_labels.append("migration_stopped")
    else:
        required_labels.extend(("position", "radius"))
    missing_labels = [label for label in required_labels if label not in labels]
    if missing_labels:
        raise SystemExit(
            f"Missing required cell data labels in {xml_path}: "
            + ", ".join(missing_labels)
        )

    data_filename = simplified_data.findtext("filename")
    if not data_filename:
        raise SystemExit(f"No cell data filename found in {xml_path}")
    cells = loadmat(xml_path.parent / data_filename)["cells"]

    cell_type_index = labels["cell_type"]
    required_indices = [cell_type_index]
    if metric == "cp":
        required_indices.append(labels["migration_stopped"])
    else:
        required_indices.extend((labels["position"] + 1, labels["radius"]))
    if cells.ndim != 2 or max(required_indices) >= cells.shape[0]:
        raise SystemExit(f"Cell data matrix has an unexpected shape: {cells.shape}")

    cell_types_by_cell = cells[cell_type_index, :]
    is_mutant = cell_types_by_cell == int(mutant_type.attrib["ID"])
    if metric == "cp":
        mutant_count = int(is_mutant.sum())
        stopped = cells[labels["migration_stopped"], :] == 1
        stopped_count = int((is_mutant & stopped).sum())
        if not mutant_count:
            return None
        return 100.0 * stopped_count / mutant_count

    is_pial = cell_types_by_cell == int(pial_type.attrib["ID"])
    return average_distance_to_pia(cells, labels, is_mutant, is_pial)


def main():
    project_dir = Path(__file__).resolve().parent
    output_dir = project_dir.parents[1] / "output"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--mutant-zones-dir",
        "--zones-dir",
        dest="mutant_zones_dir",
        type=Path,
        default=output_dir / "zones",
        help="directory containing mutant zones XML and MAT snapshots",
    )
    parser.add_argument(
        "--wt-zones-dir",
        type=Path,
        default=output_dir / "zones_wt",
        help="directory containing WT zones XML and MAT snapshots",
    )
    args = parser.parse_args()

    for dataset_name, zones_dir in (
        ("Mutant", args.mutant_zones_dir),
        ("WT", args.wt_zones_dir),
    ):
        print(f"{dataset_name}:")
        for age, target_time, metric in SNAPSHOTS:
            xml_path, root, snapshot_time = find_nearest_snapshot(
                zones_dir, target_time
            )
            value = calculate_metric(xml_path, root, metric)
            time_label = f"{age} ~{target_time:.0f}min"
            if metric == "cp":
                value_text = "N/A" if value is None else f"{value:.1f}%"
                print(
                    f"% nexmif_mutant cells in CP ({time_label}): {value_text}"
                )
            else:
                value_text = (
                    "N/A" if value is None else f"{value:.2f} microns"
                )
                print(f"mean distance to pia ({time_label}): {value_text}")
            if not np.isclose(snapshot_time, target_time, rtol=0.0, atol=1e-6):
                print(
                    f"  (using nearest snapshot at {snapshot_time:g} min: "
                    f"{xml_path.name})"
                )


if __name__ == "__main__":
    main()
