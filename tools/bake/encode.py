# float irradiance -> log-encoded 8-bit JPEG (decoded in the shader as exp2(v*17-10)-2^-10)
import sys, numpy as np
from PIL import Image
f,W,out=sys.argv[1],int(sys.argv[2]),sys.argv[3]
E=np.fromfile(f,np.float32).reshape(W,W,3)
v=(np.log2(np.maximum(E+2**-10,2**-10))+10)/17
rng=np.random.default_rng(1);v=v*255+(rng.random(v.shape)+rng.random(v.shape)-1)*0.5
Image.fromarray(np.clip(np.rint(v),0,255).astype(np.uint8)).save(out,quality=93,subsampling=0,optimize=False)
print(out,'max E %.2f  mean %.3f'%(E.max(),E.mean()))
