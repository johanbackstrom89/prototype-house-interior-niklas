# prepares materials and sky data for the baker
import json,struct,base64
import numpy as np
d=json.load(open('in/scene.json'))
m=[]
for x in d['mats']:
    a=x['alb']; k=1-0.55*x['metal']; m+= [a[0]*k,a[1]*k,a[2]*k,float(x['ds']),float(x['tr'])]
np.array(m,np.float32).tofile('in/mats.bin')
np.array(d['counts'])
def rgbe(path):
    b=open(path,'rb').read()
    i=b.index(b'\n\n')+2; j=b.index(b'\n',i); dims=b[i:j].decode().split(); H,W=int(dims[1]),int(dims[3]); p=j+1
    img=np.zeros((H,W,4),np.uint8)
    for y in range(H):
        if b[p]==2 and b[p+1]==2:
            p+=4
            for c in range(4):
                x=0
                while x<W:
                    n=b[p];p+=1
                    if n>128:
                        n-=128;img[y,x:x+n,c]=b[p];p+=1
                    else:
                        img[y,x:x+n,c]=np.frombuffer(b[p:p+n],np.uint8);p+=n
                    x+=n
        else:
            img[y]=np.frombuffer(b[p:p+W*4],np.uint8).reshape(W,4);p+=W*4
    e=img[...,3].astype(np.int32);f=np.where(img[...,3]>0,np.ldexp(1.0,e-136),0)
    return (img[...,:3].astype(np.float64)*f[...,None]).astype(np.float32)
for f in ['quarry_01_1k.hdr','spruit_sunrise_1k.hdr','venice_sunset_1k.hdr']:
    raw=base64.b64decode(open('../site/data/'+f+'.txt').read())
    open('/tmp/'+f,'wb').write(raw);s=rgbe('/tmp/'+f)
    up=s[:s.shape[0]//2].mean(axis=2)
    print(f,s.shape,'max %.1f p99 %.2f p99.9 %.2f median sky %.3f'%(s.max(),np.percentile(up,99),np.percentile(up,99.9),np.median(up)))
    with open('in/'+f+'.bin','wb') as fo: fo.write(struct.pack('ii',s.shape[1],s.shape[0])); fo.write(s.tobytes())
