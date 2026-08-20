from numba import njit
import numpy as np 


@njit
def get_partons_provenance_ttHbb_dileptonic_v2(pdgIds, array_builder):
    """
    This function assigns particle provenance (origin) for b-quarks in a dileptonic ttH -> bb process,
    where the Higgs decays into two b-quarks, and both the top and anti-top quarks decay, producing
    additional b-quarks.

    1 = higgs bquarks,
    2 = top bquark,
    3 = antitop bquark,
    4 = additional radiation (if present)
    """

    for ids in pdgIds:
        from_part = [-1] * max(4, len(ids))
        if len(ids) <4:
            raise Exception("len of ids cannot be <4, since 2 b from H,  2b from tt")
        elif len(ids) == 4:
            from_part[0] = 1
            from_part[1] = 1
            from_part[2] = 2
            from_part[3] = 3
        else:
            from_part[0] = 1
            from_part[1] = 1
            from_part[2] = -1
            from_part[3] = 2
            from_part[4] = 3
            if len(ids)>5:
                for i in range(len(ids)-5):
                    from_part[5+i] = -1
        array_builder.begin_list()
        for i in from_part:
            array_builder.append(i)
        array_builder.end_list()
    return array_builder


@njit
def get_partons_provenance_ttHbb_dileptonic_flatMass(pdgIds, array_builder):
    """
    This function assigns particle provenance (origin) for b-quarks in a dileptonic ttH -> bb process,
    where the Higgs decays into two b-quarks, and both the top and anti-top quarks decay, producing
    additional b-quarks.

    1 = higgs bquarks,
    2 = top bquark,
    3 = antitop bquark,
    -1 = additional radiation (if present)
    """

    for ids in pdgIds:
        from_part = [-1] * max(4, len(ids))
        if len(ids) <4:
            raise Exception("len of ids cannot be <4, since 2 b from H,  2b from tt")
        elif len(ids) == 4:
            from_part[0] = 1
            from_part[1] = 1
            from_part[2] = 2
            from_part[3] = 3
        else:
            from_part[0] = 1
            from_part[1] = 1
            from_part[2] = 2
            from_part[3] = 3
            from_part[4] = -1
            if len(ids)>5:
                for i in range(len(ids)-5):
                    from_part[5+i] = -1
        array_builder.begin_list()
        for i in from_part:
            array_builder.append(i)
        array_builder.end_list()
    return array_builder
