"""Assemble the merged haze grid as a TS NLTE binary (Gerber layout). argv: FINAL_DIR"""
import glob, json, sys
import pipeline.o_departure_grid as G
d = sys.argv[1]
files = sorted(glob.glob(d + '/npz/*.npz'))
r = G.assemble(d + '/npz', d + '/o41f-haze-experimental.bin', d + '/o41f-haze-experimental.aux',
               header_text='Bride O41f NLTE b, MARCS, UV line haze (VALD union v1, absorption) RYA-1282', files=files)
print(json.dumps(r))
