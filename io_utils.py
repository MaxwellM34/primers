import json
import os

# Read FASTA sequence (skip header lines).
def read_fasta(path):
    with open(path, 'r') as file:
        lines = [line.strip() for line in file]

    sequence_parts = []
    for line in lines:
        if not line or line.startswith('>'):
            continue
        sequence_parts.append(line)

    sequence = ''.join(sequence_parts)
    if not sequence:
        raise ValueError(f'No sequence data found in {path}')
    return sequence

def read_json(filename):    
    try:
        # Open the file in read mode ('r') using a 'with' statement
        with open(filename, 'r') as file:
            # Use json.load() to parse the data into a Python dictionary
            return json.load(file)

    except FileNotFoundError:
        print(f"\nError: The file '{filename}' was not found.")
    except json.JSONDecodeError:
        print(f"\nError: Could not decode JSON from the file '{filename}'. Check the file format.")
    except Exception as e:
        print(f"\nAn unexpected error occurred: {e}")

def is_greenlight_taqman(p):
    left = p["left"]
    right = p["right"]
    internal = p["internal"]
    pair = p["pair"]

    if (
        # Product
        (70 <= pair["PRODUCT_SIZE"] <= 150) and
        (80.0 <= pair["PRODUCT_TM"] <= 90.0) and

        # Primer Tm + matching
        (57.0 <= left["TM"] <= 60.5) and
        (57.0 <= right["TM"] <= 60.5) and
        (abs(left["TM"] - right["TM"]) <= 1.5) and

        # Primer GC
        (35.0 <= left["GC_PERCENT"] <= 60.0) and
        (35.0 <= right["GC_PERCENT"] <= 60.0) and

        # Primer binding (percent bound)
        (25.0 <= left["BOUND"] <= 40.0) and
        (25.0 <= right["BOUND"] <= 40.0) and

        # Primer 3' end stability (deltaG metric)
        (2.0 <= left["END_STABILITY"] <= 6.0) and
        (2.0 <= right["END_STABILITY"] <= 6.0) and

        # Primer structure TH (must be well below Ta=61)
        (left["SELF_ANY_TH"] <= 35.0) and
        (left["SELF_END_TH"] <= 35.0) and
        (left["HAIRPIN_TH"] <= 35.0) and
        (right["SELF_ANY_TH"] <= 35.0) and
        (right["SELF_END_TH"] <= 35.0) and
        (right["HAIRPIN_TH"] <= 35.0) and

        # Primer-primer dimers TH
        (pair["COMPL_ANY_TH"] <= 35.0) and
        (pair["COMPL_END_TH"] <= 35.0) and

        # Probe Tm relationship
        (65.0 <= internal["TM"] <= 75.0) and
        (internal["TM"] >= max(left["TM"], right["TM"]) + 5.0) and
        (internal["TM"] <= max(left["TM"], right["TM"]) + 15.0) and

        # Probe GC
        (40.0 <= internal["GC_PERCENT"] <= 65.0) and
        
        # Probe binding - HIGH CONFIDENCE ZONE
        (60.0 <= internal["BOUND"] <= 85.0) and

        # Probe structure TH
        (internal["SELF_ANY_TH"] <= 35.0) and
        (internal["SELF_END_TH"] <= 35.0) and
        (internal["HAIRPIN_TH"] <= 35.0)
        ):
        return "Pass"
    
