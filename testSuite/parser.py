import csv
import os

# Build path to CSV relative to this script location
script_dir = os.path.dirname(__file__)
csv_path = os.path.join(script_dir, "data", "final_may_sims_formatted.csv")

# Read the scenario data from a CSV file
scenarios = []
with open(csv_path, "r", newline="") as file:
    reader = csv.reader(file)
    next(reader, None)  # Skip the header row if present
    for row in reader:
        scenarios.append(row)

# Generate the C++ code
cpp_code = "#include <vector>\n\n"

# Dictionary to hold the data for each scenario (grouped every 100 rows)
scenario_data = {}
for i, scenario in enumerate(scenarios):
    scenario_id = i // 100 + 1  # Assuming each scenario has 100 data points
    scenario_data.setdefault(scenario_id, []).append(scenario)


def has_fields(entry, indices):
    """Return True if entry has non-empty values for all indices."""
    return all((idx < len(entry) and entry[idx] != "") for idx in indices)


def format_entry(entry, indices, meta):
    """Format a C++ initializer for the given entry indices and meta value.
    Assumes caller already verified presence with has_fields.
    """
    values = [entry[idx] for idx in indices]
    return f"    {{{', '.join(values)}, {meta}}},\n"


# For each scenario group, build up to six sim vectors. If a row doesn't contain
# the expected columns for a particular sim, that row is skipped for that sim.
for scenario_id, data in scenario_data.items():
    # Scenario 1: columns 0..3, meta starts at 61 and decrements per-row
    cpp_code += f"\nstd::vector<std::vector<float>> sim{1} = {{\n"
    i = 0
    for entry in data:
        idxs = [0, 1, 2, 3]
        if not has_fields(entry, idxs):
            continue
        cpp_code += format_entry(entry, idxs, 61 - i)
        i += 1
    cpp_code += "};\n"

    # Scenario 2: columns 4..7
    cpp_code += f"\nstd::vector<std::vector<float>> sim{2} = {{\n"
    i = 0
    for entry in data:
        idxs = [4, 5, 6, 7]
        if not has_fields(entry, idxs):
            continue
        cpp_code += format_entry(entry, idxs, 70 - i)
        i += 1
    cpp_code += "};\n"

    # Scenario 3: columns 8..11
    cpp_code += f"\nstd::vector<std::vector<float>> sim{3} = {{\n"
    i = 0
    for entry in data:
        idxs = [8, 9, 10, 11]
        if not has_fields(entry, idxs):
            continue
        cpp_code += format_entry(entry, idxs, 79 - i)
        i += 1
    cpp_code += "};\n"

    # Scenario 4: columns 12..15
    cpp_code += f"\nstd::vector<std::vector<float>> sim{4} = {{\n"
    i = 0
    for entry in data:
        idxs = [12, 13, 14, 15]
        if not has_fields(entry, idxs):
            continue
        cpp_code += format_entry(entry, idxs, 94 - i)
        i += 1
    cpp_code += "};\n"

    # Scenario 5: columns 16..19
    cpp_code += f"\nstd::vector<std::vector<float>> sim{5} = {{\n"
    i = 0
    for entry in data:
        idxs = [16, 17, 18, 19]
        if not has_fields(entry, idxs):
            continue
        cpp_code += format_entry(entry, idxs, 77 - i)
        i += 1
    cpp_code += "};\n"

    # Scenario 6: columns 20..23
    cpp_code += f"\nstd::vector<std::vector<float>> sim{6} = {{\n"
    i = 0
    for entry in data:
        idxs = [20, 21, 22, 23]
        if not has_fields(entry, idxs):
            continue
        cpp_code += format_entry(entry, idxs, 59 - i)
        i += 1
    cpp_code += "};\n"


# Write the generated C++ code to a file in the repository root
out_path = os.path.join(script_dir, os.pardir, "Data.cpp")
out_path = os.path.abspath(out_path)
with open(out_path, "w", newline="") as file:
    file.write(cpp_code)

print(f"Data.cpp file has been generated at: {out_path}")
