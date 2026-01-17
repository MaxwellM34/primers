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
