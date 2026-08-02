"""Session 9 -- autonomous overnight experiment driver.

Nothing in here imports from, writes to, or mutates session 6/7/8 outputs.
It READS session 6/7/8 source as a library (channel7, decoders, evaluate7,
s8_grid, s8_decoders*) and writes only to results/auto/, plots9/, report9.md.
"""
