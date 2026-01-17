from io_utils import read_json

trios = read_json('all_trios.json')

i=0

maxes = {

    "COMPL_ANY_TH": 40,
    "COMPL_END_TH": 30,
    "PRODUCT_SIZE": 200,
    "PRODUCT_TM": 84.24231595233852

}


for trio in trios["trios"]:
    
    if trio['pair']['COMPL_ANY_TH'] >= 30:
        score[i]['DEATH'] = True
    


    pass
