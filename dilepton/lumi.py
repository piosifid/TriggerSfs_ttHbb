import os

# Function to convert and round the integrated luminosity from picobarn to femtobarn
def femtobarn(picobarn, digits=None):
    if round:
        return round((picobarn) / 1000.0, digits)
    else:
        return picobarn / 1000.0


# Integrated luminosity [pb^-1] for each data-taking year
lumi = {
    "2016_PreVFP": {
        "B": 5829.427727,
        "C": 2601.678092,
        "D": 4286.031797,
        "E": 4065.974751,
        "F": 2865.073752,
        "tot": 19648.186119,
    },
    "2016_PostVFP": {
        "F": 584.321253,
        "G": 7653.261227,
        "H": 8740.119304,
        "tot": 16977.701784,
    },
    "2017": {
        "B": 4803.371586,
        "C": 9574.029838,
        "D": 4247.792714,
        "E": 9314.581016,
        "F": 13539.905374,
        "tot": 41479.680528,
    },
    "2018": {
        "A": 14027.614284,
        "B": 7066.552169,
        "C": 6898.816878,
        "D": 31839.492009,
        "tot": 59832.47534,
    },
    "2022_preEE": {
        "C": 5010.4,
        "D": 2970.0,
        "tot": 7980.4,
    },
    "2022_postEE": {
        "E": 5807.0,
        "F": 17781.9,
        "G": 3082.8,
        "tot": 26671.7,
    },
    "2023_preBPix": {
        "C": 17794,
        "tot": 17794,
    },
    "2023_postBPix": {
        "D": 9451,
        "tot": 9451,
    },
    "2024": {
        "C": 7240,
        "D": 7960,
        "E": 11320,
        "F": 27760,
        "G": 37770,
        "H": 5440,
        "I": 11470,
        "tot": 108960,
    },
}


