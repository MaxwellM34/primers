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