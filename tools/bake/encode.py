# float irradiance -> log-encoded 8-bit lossless WebP with 4x4 ordered dither (decoded in the shader as exp2(v*17-10)-2^-10)
import sys, numpy as np
from PIL import Image
f,W,out=sys.argv[1],int(sys.argv[2]),sys.argv[3]
E=np.fromfile(f,np.float32).reshape(W,W,3)
v=(np.log2(np.maximum(E+2**-10,2**-10))+10)/17*255
B=np.array([[0,8,2,10],[12,4,14,6],[3,11,1,9],[15,7,13,5]])/16-0.5+1/32
q=np.clip(np.floor(v+0.5+np.tile(B,(W//4,W//4))[...,None]),0,255).astype(np.uint8)
Image.fromarray(q).save(out,'WEBP',lossless=True,quality=60,method=4)
print(out,'max E %.2f  mean %.3f'%(E.max(),E.mean()))
