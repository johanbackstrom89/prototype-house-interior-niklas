# median irradiance on floor, ceiling and walls per room and light set (drives eye adaptation in the page)
import numpy as np,json
P=np.fromfile('in/pos.bin',np.float32).reshape(-1,3,3);uv=np.fromfile('out/uv_full.bin',np.float32).reshape(-1,3,2)
e1=P[:,1]-P[:,0];e2=P[:,2]-P[:,0];n=np.cross(e1,e2);n/=np.linalg.norm(n,axis=1)[:,None]+1e-12
area=0.5*np.linalg.norm(np.cross(e1,e2),axis=1);bigi=np.where(area>0.05)[0]
def find(p,nrm):
    cand=bigi[np.abs(n[bigi]@np.array(nrm))>0.99]
    for t in cand:
        a=P[t,0];v0=e1[t];v1=e2[t];v2=np.array(p)-a
        if abs(np.dot(v2,n[t]))>0.01:continue
        d00,d01,d11,d20,d21=v0@v0,v0@v1,v1@v1,v2@v0,v2@v1;den=d00*d11-d01*d01
        s=(d11*d20-d01*d21)/den;q=(d00*d21-d01*d20)/den
        if s>=-1e-4 and q>=-1e-4 and s+q<=1+1e-4:return uv[t,0]+s*(uv[t,1]-uv[t,0])+q*(uv[t,2]-uv[t,0])
rooms={'bed':(0,5,0,3.5),'hall':(5,9.5,0,3.5),'bath':(9.5,14,0,3.5),'living':(0,7,3.5,9),'kitchen':(7,14,3.5,9)}
pts={}
for r,(x0,x1,z0,z1) in rooms.items():
    tx0=x0+(.125 if x0==0 else .06);tx1=x1-(.125 if x1==14 else .06);tz0=z0+(.125 if z0==0 else .06);tz1=z1-(.125 if z1==9 else .06);L=[]
    for fx in (.3,.5,.7):
        for fz in (.3,.5,.7):L+=[((x0+(x1-x0)*fx,0,z0+(z1-z0)*fz),(0,1,0)),((x0+(x1-x0)*fx,2.7,z0+(z1-z0)*fz),(0,1,0))]
        for y in (.8,1.6):L+=[((x0+(x1-x0)*fx,y,tz0),(0,0,1)),((x0+(x1-x0)*fx,y,tz1),(0,0,1))]
    for fz in (.3,.5,.7):
        for y in (.8,1.6):L+=[((tx0,y,z0+(z1-z0)*fz),(1,0,0)),((tx1,y,z0+(z1-z0)*fz),(1,0,0))]
    pts[r]=[u for u in (find(p,nn) for p,nn in L) if u is not None]
meta={}
for s in ['dag','morgon','kvall','natt','lamps']:
    E=np.fromfile(f'out/E_{s}.f32',np.float32).reshape(4096,4096,3);meta[s]={}
    for r in rooms:
        v=[E[int(u[1]),int(u[0])]@np.array([.2126,.7152,.0722]) for u in pts[r]];meta[s][r]=round(float(np.median(v)),4)
print(json.dumps(meta));json.dump(meta,open('../site/data/lm_meta.json','w'))
