# run one bake set: python3 run.py SET W nSun nLamp nGI bounces ds
import json,math,subprocess,sys,os
import numpy as np
d=json.load(open('in/scene.json'));T=d['times']
S,W,nSun,nLamp,nGI,bnc,ds=sys.argv[1],int(sys.argv[2]),*map(int,sys.argv[3:8])
def lin(h):
    c=[int(h[i:i+2],16)/255 for i in (1,3,5)];return [x/12.92 if x<=.04045 else ((x+.055)/1.055)**2.4 for x in c]
SKYBOOST=float(os.environ.get('SKYBOOST','1'))
lines=[];sun=[0,1,0,0,0,0,0];sky='none 0 4'
def lamp_lines(mult):
    out=[]
    for L in d['lights']:
        k=mult(L)
        if k<=0:continue
        c=[x*L['I']*k for x in L['col']];p=L['pos']
        if L['type']=='RectAreaLight':
            out.append(f"2 {p[0]} {p[1]} {p[2]} {c[0]} {c[1]} {c[2]} 0 0 {L['dir'][0]} {L['dir'][1]} {L['dir'][2]} 0 0 {L['w']} {L['h']} {' '.join(map(str,L['right']))} {' '.join(map(str,L['up']))}")
        elif L['type']=='SpotLight':
            out.append(f"1 {p[0]} {p[1]} {p[2]} {c[0]} {c[1]} {c[2]} 0.03 0.25 {L['dir'][0]} {L['dir'][1]} {L['dir'][2]} {math.cos(L['angle'])} {math.cos(L['angle']*(1-L['pen']))} 0 0 0 0 0 0 0 0")
        else:
            floor=L['I']==5
            out.append(f"0 {p[0]} {p[1]} {p[2]} {c[0]} {c[1]} {c[2]} 0.04 {0.05 if floor else 0.2} 0 0 0 0 0 0 0 0 0 0 0 0 0")
    return out
if S=='lamps':
    lines=lamp_lines(lambda L:1-L['a'])
else:
    t=T[S];az,el=math.radians(t['az']),math.radians(t['el'])
    dr=[math.sin(az)*math.cos(el),math.sin(el),math.cos(az)*math.cos(el)]
    sc=[x*(t['si'] if t['el']>0 else 0) for x in lin(t['sun'])]
    sun=dr+sc+[0.0095]
    sky=f"in/{t['hdr']}.bin {t['bg']*SKYBOOST} 4"
    lines=lamp_lines(lambda L:L['a'])
cfg=f"{W} {W} {nSun} {nLamp} {nGI} {bnc} {ds} out/E_{S}.f32\n{' '.join(map(str,sun))}\n{sky}\n{len(lines)}\n"+'\n'.join(lines)+'\n'
open(f'out/cfg_{S}.txt','w').write(cfg)
r=subprocess.run(['./baker',f'out/cfg_{S}.txt'],capture_output=True,text=True);print(r.stderr[-600:])
