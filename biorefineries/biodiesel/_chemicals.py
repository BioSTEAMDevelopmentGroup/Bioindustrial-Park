# -*- coding: utf-8 -*-
"""
.. autofunction:: biorefineries.biodiesel._chemicals.create_biodiesel_chemicals

"""
__all__ = ('create_biodiesel_chemicals',)

def create_biodiesel_chemicals(yeast_includes_nitrogen=None):
    """
    Return the default chemicals for biodiesel production (oilcane chemicals,
    which include the lipids, methanol, glycerol, and catalysts needed).
    """
    # Imported here to avoid a circular import (the cane library depends
    # on the biodiesel library).
    from biorefineries.cane import create_oilcane_chemicals
    return create_oilcane_chemicals(yeast_includes_nitrogen)
