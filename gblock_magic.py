from primer3 import bindings
import json
import random
random.seed(67)
'''
    
    "PRIMER_LEFT_0_SEQUENCE": "CTATTTGAAGGAGTCTAGCAGC",
    "PRIMER_RIGHT_0_SEQUENCE": "CGAGAGGGTCATTTAAACATTG",
    "PRIMER_INTERNAL_0_SEQUENCE": "ACCTCGTCCGTGTTACCAGACCAA",

'''

bases = ["A", "C", "G", "T"]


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


data = read_json("example.json")


gblock = 0
print()


def probeLeftFiller(data, data_index):
    fillerCount = (data['data'][f"PRIMER_INTERNAL_{data_index}"][0]
                     - (data['data'][f"PRIMER_LEFT_{data_index}"][0] + data['data'][f"PRIMER_LEFT_{data_index}"][1]))
    return fillerCount

def probeRightFiller(data, data_index):
    fillerCount = ((data['data'][f"PRIMER_RIGHT_{data_index}"][0] - [f"PRIMER_RIGHT_{data_index}"][1]) 
                   - (data['data'][f"PRIMER_INTERNAL_{data_index}"][0] + data['data'][f"PRIMER_INTERNAL_{data_index}"][1]))
    return fillerCount

def noProbeFillerCount(data, data_index):
    fillerCount = ((data['data'][f"PRIMER_RIGHT_{data_index}"][0] - data['data'][f"PRIMER_RIGHT_{data_index}"][1]) 
                   - (data['data'][f"PRIMER_LEFT_{data_index}"][0] + data['data'][f"PRIMER_LEFT_{data_index}"][1]))
    return fillerCount

def get_filler_count(data, isProbe, side, data_index):
    if isProbe and side == "left":
        fillerCount = probeLeftFiller(data, data_index)
    elif isProbe and side == "right":
        fillerCount = probeLeftFiller(data, data_index)
    else:
        fillerCount = noProbeFillerCount(data, data_index)

    return fillerCount
    
def reverse_complement(seq):
    complement_table = str.maketrans("ATCGatcg", "TAGCtagc")
    complement = seq.translate(complement_table)
    return complement[::-1]

def gblock_create(data, isProbe, data_index):
    upStream = "".join(random.choices(bases, k=30))
    downStream = "".join(random.choices(bases, k=30))
    fPrime = data['data'][f"PRIMER_LEFT_{data_index}_SEQUENCE"]
    rPrime = reverse_complement(data['data'][f"PRIMER_RIGHT_{data_index}_SEQUENCE"])
    if isProbe == True:
        probe = data['data'][f"PRIMER_INTERNAL_{data_index}_SEQUENCE"]
        fInnerFiller = "".join(random.choices(bases, k=get_filler_count(data, True, "left", data_index)))
        rInnerFiller = "".join(random.choices(bases, k=get_filler_count(data, True, "left", data_index)))
        gblock = upStream + fPrime + fInnerFiller + probe + rInnerFiller + rPrime + downStream
        return gblock
    else:
        innerFiller = "".join(random.choices(bases, k=get_filler_count(data, False, None, data_index)))
        gblock = upStream + fPrime + innerFiller + rPrime + downStream
    return gblock

print(gblock_create(data, True, 0))

gblock = gblock_create(data, True, 0)

result = bindings.calc_hairpin(gblock)

print(result)




