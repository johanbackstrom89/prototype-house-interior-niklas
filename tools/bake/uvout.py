# per-corner light-map UVs for the page: uint16 normalized, base64
import numpy as np,base64,sys
uv=np.fromfile('out/uv_full.bin',np.float32).reshape(-1,2);W=float(sys.argv[1])
u=np.clip(uv[:,0]/W,0,1);v=np.clip(1-uv[:,1]/W,0,1)
q=np.stack([u,v],1).reshape(-1);q=np.rint(q*65535).astype('<u2')
open(sys.argv[2],'w').write(base64.b64encode(q.tobytes()).decode());print('uv corners',len(uv))
