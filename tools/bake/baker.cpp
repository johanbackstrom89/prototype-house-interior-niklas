// Light-map baker: direct light (sun, point, spot, rect) with soft ray-traced shadows,
// sky light through windows and multi-bounce diffuse indirect light by gathering rays.
// Output: float RGB irradiance per texel (three.js convention: outgoing = albedo/pi * E).
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <vector>
#include <string>
#include <algorithm>
#include <cstdint>
#include <omp.h>
using namespace std;
struct V{float x,y,z;};
static inline V operator+(V a,V b){return{a.x+b.x,a.y+b.y,a.z+b.z};}
static inline V operator-(V a,V b){return{a.x-b.x,a.y-b.y,a.z-b.z};}
static inline V operator*(V a,float s){return{a.x*s,a.y*s,a.z*s};}
static inline V mul(V a,V b){return{a.x*b.x,a.y*b.y,a.z*b.z};}
static inline float dot(V a,V b){return a.x*b.x+a.y*b.y+a.z*b.z;}
static inline V cross(V a,V b){return{a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
static inline float len(V a){return sqrtf(dot(a,a));}
static inline V nrm(V a){float l=len(a);return l>1e-20f?a*(1/l):V{0,1,0};}
template<class T> vector<T> readv(const string&f){FILE*fp=fopen(f.c_str(),"rb");if(!fp){fprintf(stderr,"missing %s\n",f.c_str());exit(1);}fseek(fp,0,SEEK_END);long n=ftell(fp);fseek(fp,0,SEEK_SET);vector<T>v(n/sizeof(T));if(fread(v.data(),sizeof(T),v.size(),fp)){};fclose(fp);return v;}

// ---------------- geometry + BVH ----------------
int NT;vector<V> A,E1,E2,GN;vector<int> TM;
// tracing primitives: large triangles split into pieces; PA/PE1/PE2 geometry, PP parent triangle
int NP;vector<V> PA,PE1,PE2;vector<int> PP;
void subdiv(int par,V a,V b,V c,int depth){float l=max(len(b-a),max(len(c-b),len(a-c)));if(l>0.6f&&depth<12){V ab=(a+b)*.5f,bc=(b+c)*.5f,ca=(c+a)*.5f;subdiv(par,a,ab,ca,depth+1);subdiv(par,ab,b,bc,depth+1);subdiv(par,ca,bc,c,depth+1);subdiv(par,ab,bc,ca,depth+1);return;}PA.push_back(a);PE1.push_back(b-a);PE2.push_back(c-a);PP.push_back(par);}
struct Mat{V alb;float ds,tr;};vector<Mat> mats;
struct Node{float mn[3],mx[3];int left,count;};// count>0: leaf, left=first prim index
vector<Node> nodes;vector<int> prim;
void build(){vector<V> cen(NP);vector<V> bmn(NP),bmx(NP);
  for(int t=0;t<NP;t++){V a=PA[t],b=PA[t]+PE1[t],c=PA[t]+PE2[t];bmn[t]={min(a.x,min(b.x,c.x)),min(a.y,min(b.y,c.y)),min(a.z,min(b.z,c.z))};bmx[t]={max(a.x,max(b.x,c.x)),max(a.y,max(b.y,c.y)),max(a.z,max(b.z,c.z))};cen[t]=(bmn[t]+bmx[t])*.5f;}
  prim.resize(NP);for(int i=0;i<NP;i++)prim[i]=i;nodes.reserve(NP*2);
  struct Job{int node,start,end;};vector<Job> st;nodes.push_back({});st.push_back({0,0,NP});
  while(!st.empty()){Job j=st.back();st.pop_back();Node&nd=nodes[j.node];
    float mn[3]={1e30f,1e30f,1e30f},mx[3]={-1e30f,-1e30f,-1e30f},cmn[3]={1e30f,1e30f,1e30f},cmx[3]={-1e30f,-1e30f,-1e30f};
    for(int i=j.start;i<j.end;i++){int t=prim[i];const float*a=&bmn[t].x,*b=&bmx[t].x,*c=&cen[t].x;for(int k=0;k<3;k++){mn[k]=min(mn[k],a[k]);mx[k]=max(mx[k],b[k]);cmn[k]=min(cmn[k],c[k]);cmx[k]=max(cmx[k],c[k]);}}
    memcpy(nd.mn,mn,12);memcpy(nd.mx,mx,12);int n=j.end-j.start;
    if(n<=4){nd.left=j.start;nd.count=n;continue;}
    // binned SAH
    const int NB=12;int bestAx=-1,bestB=0;float bestC=1e30f;
    for(int ax=0;ax<3;ax++){float ext=cmx[ax]-cmn[ax];if(ext<1e-7f)continue;int cnt[NB]={0};float bm[NB][3],bM[NB][3];for(int b=0;b<NB;b++)for(int k=0;k<3;k++){bm[b][k]=1e30f;bM[b][k]=-1e30f;}
      for(int i=j.start;i<j.end;i++){int t=prim[i];int b=min(NB-1,(int)((((&cen[t].x)[ax])-cmn[ax])/ext*NB));cnt[b]++;for(int k=0;k<3;k++){bm[b][k]=min(bm[b][k],(&bmn[t].x)[k]);bM[b][k]=max(bM[b][k],(&bmx[t].x)[k]);}}
      for(int s=1;s<NB;s++){float lm[3]={1e30f,1e30f,1e30f},lM[3]={-1e30f,-1e30f,-1e30f},rm[3]={1e30f,1e30f,1e30f},rM[3]={-1e30f,-1e30f,-1e30f};int lc=0,rc=0;
        for(int b=0;b<s;b++){lc+=cnt[b];for(int k=0;k<3;k++){lm[k]=min(lm[k],bm[b][k]);lM[k]=max(lM[k],bM[b][k]);}}
        for(int b=s;b<NB;b++){rc+=cnt[b];for(int k=0;k<3;k++){rm[k]=min(rm[k],bm[b][k]);rM[k]=max(rM[k],bM[b][k]);}}
        if(!lc||!rc)continue;auto sa=[](float*a,float*b){float x=b[0]-a[0],y=b[1]-a[1],z=b[2]-a[2];return x*y+y*z+z*x;};
        float c=lc*sa(lm,lM)+rc*sa(rm,rM);if(c<bestC){bestC=c;bestAx=ax;bestB=s;}}}
    int mid;
    if(bestAx<0){mid=(j.start+j.end)/2;}else{float ext=cmx[bestAx]-cmn[bestAx];auto it=partition(prim.begin()+j.start,prim.begin()+j.end,[&](int t){return min(NB-1,(int)((((&cen[t].x)[bestAx])-cmn[bestAx])/ext*NB))<bestB;});mid=it-prim.begin();if(mid==j.start||mid==j.end)mid=(j.start+j.end)/2;}
    int l=nodes.size();nodes.push_back({});nodes.push_back({});nodes[j.node].left=l;nodes[j.node].count=0;st.push_back({l,j.start,mid});st.push_back({l+1,mid,j.end});}
  fprintf(stderr,"bvh nodes %zu\n",nodes.size());}
struct Hit{float t,u,v;int tri;};
static inline bool slab(const Node&n,V o,V inv,float tmax){float t0=0,t1=tmax;const float*O=&o.x,*I=&inv.x;for(int k=0;k<3;k++){float a=(n.mn[k]-O[k])*I[k],b=(n.mx[k]-O[k])*I[k];if(a>b)swap(a,b);t0=max(t0,a);t1=min(t1,b);if(t0>t1)return false;}return true;}
// closest hit, skipping triangle `skip`
static inline float slabT(const Node&n,V o,V inv,float tmax){float t0=0,t1=tmax;const float*O=&o.x,*I=&inv.x;for(int k=0;k<3;k++){float a=(n.mn[k]-O[k])*I[k],b=(n.mx[k]-O[k])*I[k];if(a>b)swap(a,b);t0=max(t0,a);t1=min(t1,b);if(t0>t1)return 1e30f;}return t0;}
bool trace(V o,V d,float tmax,Hit&h,int skip=-1){V inv={1/d.x,1/d.y,1/d.z};int stack[64],sp=0;h.t=tmax;h.tri=-1;int hp=-1;
  if(slabT(nodes[0],o,inv,tmax)<1e29f)stack[sp++]=0;
  while(sp){const Node&n=nodes[stack[--sp]];
    if(n.count){for(int i=n.left;i<n.left+n.count;i++){int t=prim[i];if(PP[t]==skip)continue;V p=cross(d,PE2[t]);float det=dot(PE1[t],p);if(fabsf(det)<1e-12f)continue;float id=1/det;V s=o-PA[t];float u=dot(s,p)*id;if(u<0||u>1)continue;V q=cross(s,PE1[t]);float v=dot(d,q)*id;if(v<0||u+v>1)continue;float tt=dot(PE2[t],q)*id;if(tt>1e-5f&&tt<h.t){h.t=tt;hp=t;}}}
    else{float ta=slabT(nodes[n.left],o,inv,h.t),tb=slabT(nodes[n.left+1],o,inv,h.t);int a=n.left,b=n.left+1;if(ta>tb){swap(ta,tb);swap(a,b);}
      if(tb<1e29f)stack[sp++]=b;if(ta<1e29f)stack[sp++]=a;}}
  if(hp<0)return false;int t=PP[hp];h.tri=t;V x=o+d*h.t-A[t];// barycentrics on the parent triangle
  float d00=dot(E1[t],E1[t]),d01=dot(E1[t],E2[t]),d11=dot(E2[t],E2[t]),d20=dot(x,E1[t]),d21=dot(x,E2[t]),den=d00*d11-d01*d01;
  if(fabsf(den)<1e-20f){h.u=h.v=0;}else{h.u=(d11*d20-d01*d21)/den;h.v=(d00*d21-d01*d20)/den;}return true;}
// visibility with transmissive materials (lamp shades)
float visible(V o,V d,float tmax,int skip){float att=1;for(int k=0;k<6;k++){Hit h;if(!trace(o,d,tmax,h,skip))return att;float tr=mats[TM[h.tri]].tr;if(tr<=0)return 0;att*=tr;o=o+d*(h.t+1e-4f);tmax-=h.t+1e-4f;skip=h.tri;if(tmax<=0)return att;}return att;}

// ---------------- sampling ----------------
static inline uint32_t hsh(uint32_t x){x^=x>>16;x*=0x7feb352d;x^=x>>15;x*=0x846ca68b;x^=x>>16;return x;}
static inline float r01(uint32_t&s){s=hsh(s+0x9e3779b9);return (s>>8)*(1.0f/16777216.0f);}
static inline void onb(V n,V&t,V&b){float s=n.z>=0?1.f:-1.f;float a=-1/(s+n.z),bb=n.x*n.y*a;t={1+s*n.x*n.x*a,s*bb,-s*n.x};b={bb,s+n.y*n.y*a,-n.y};}
// R2 low discrepancy with per-texel shift
static inline void r2(int i,float sx,float sy,float&a,float&b){a=fmodf(sx+i*0.7548776662f,1.f);b=fmodf(sy+i*0.5698402910f,1.f);}

// ---------------- light map texels ----------------
int W,H;vector<float> UVp;vector<uint8_t> cull;
struct Tex{int tri;float b1,b2;};
vector<Tex> rasterize(int w,int h,float scale){vector<Tex> T(w*h,{-1,0,0});vector<float> best(w*h,1e9f);
  for(int t=0;t<NT;t++){if(cull[t])continue;float x[3],y[3];for(int k=0;k<3;k++){x[k]=UVp[(t*3+k)*2]*scale;y[k]=UVp[(t*3+k)*2+1]*scale;}
    float area=(x[1]-x[0])*(y[2]-y[0])-(x[2]-x[0])*(y[1]-y[0]);if(fabsf(area)<1e-12f)continue;
    int x0=max(0,(int)floorf(min(x[0],min(x[1],x[2]))-1)),x1=min(w-1,(int)ceilf(max(x[0],max(x[1],x[2]))+1));
    int y0=max(0,(int)floorf(min(y[0],min(y[1],y[2]))-1)),y1=min(h-1,(int)ceilf(max(y[0],max(y[1],y[2]))+1));
    for(int py=y0;py<=y1;py++)for(int px=x0;px<=x1;px++){float cx=px+.5f,cy=py+.5f;
      float l1=((cx-x[0])*(y[2]-y[0])-(cy-y[0])*(x[2]-x[0]))/area;// weight of v1
      float l2=((x[1]-x[0])*(cy-y[0])-(y[1]-y[0])*(cx-x[0]))/area;// weight of v2
      float l0=1-l1-l2;float d=0;
      if(l0<0||l1<0||l2<0){// distance to triangle in texels: clamp barycentrics and measure
        float c0=max(0.f,l0),c1=max(0.f,l1),c2=max(0.f,l2),s=c0+c1+c2;c1/=s;c2/=s;c0=1-c1-c2;
        float qx=c0*x[0]+c1*x[1]+c2*x[2],qy=c0*y[0]+c1*y[1]+c2*y[2];d=hypotf(qx-cx,qy-cy);if(d>0.85f)continue;l1=c1;l2=c2;}
      int i=py*w+px;if(d<best[i]){best[i]=d;T[i]={t,l1,l2};}}}
  return T;}
V texPos(const Tex&x){return A[x.tri]+E1[x.tri]*x.b1+E2[x.tri]*x.b2;}
vector<float> NS;// smooth normals per corner
V texNor(const Tex&x){int t=x.tri;const float*n=&NS[t*9];float b0=1-x.b1-x.b2;V s={n[0]*b0+n[3]*x.b1+n[6]*x.b2,n[1]*b0+n[4]*x.b1+n[7]*x.b2,n[2]*b0+n[5]*x.b1+n[8]*x.b2};s=nrm(s);if(dot(s,GN[t])<0.2f)return GN[t];return s;}

// ---------------- lights ----------------
struct Light{int type;V p,col,dir,right,up;float rad,ign,cosC,cosP,w,h;};
vector<Light> lights;V sunDir,sunCol;float sunRad=0;int skyW=0,skyH=0;vector<float> sky;float skyMul=0,skyClamp=1e9;
V skyL(V d){if(!skyW||skyMul<=0)return{0,0,0};float u=atan2f(d.z,d.x)*(0.5f/3.14159265f)+.5f,v=asinf(max(-1.f,min(1.f,d.y)))/3.14159265f+.5f;
  int x=min(skyW-1,max(0,(int)(u*skyW))),y=min(skyH-1,max(0,(int)((1-v)*skyH)));const float*s=&sky[(y*skyW+x)*3];return V{min(s[0],skyClamp),min(s[1],skyClamp),min(s[2],skyClamp)}*skyMul;}

V direct(V p,V n,V ng,int tri,uint32_t&rs,int nSun,int nLamp){V E{0,0,0};V o=p+ng*0.0015f;
  if(sunCol.x+sunCol.y+sunCol.z>0&&dot(n,sunDir)>0){V t,b;onb(sunDir,t,b);float vis=0;float sx=r01(rs),sy=r01(rs);
    for(int i=0;i<nSun;i++){float a,c;r2(i,sx,sy,a,c);float r=sqrtf(a)*sunRad,ph=c*6.2831853f;V d=nrm(sunDir+t*(r*cosf(ph))+b*(r*sinf(ph)));if(dot(ng,d)<=0)continue;vis+=visible(o,d,200,tri);}
    E=E+sunCol*(dot(n,sunDir)*vis/nSun);}
  for(auto&L:lights){float sx=r01(rs),sy=r01(rs);V acc{0,0,0};
    if(L.type==2){// rect area light, radiance L.col, one-sided along L.dir
      int ns=nLamp*2;for(int i=0;i<ns;i++){float a,c;r2(i,sx,sy,a,c);V q=L.p+L.right*((a-.5f)*L.w)+L.up*((c-.5f)*L.h);V d=q-p;float dist=len(d);d=d*(1/dist);
        float cr=dot(n,d),cs=-dot(L.dir,d);if(cr<=0||cs<=0||dot(ng,d)<=0)continue;float vis=visible(o,d,dist-0.01f,tri);acc=acc+L.col*(vis*cr*cs/(dist*dist));}
      E=E+acc*(L.w*L.h/ns);continue;}
    for(int i=0;i<nLamp;i++){float a,c;r2(i,sx,sy,a,c);// point on small sphere
      float z=1-2*a,r=sqrtf(max(0.f,1-z*z)),ph=c*6.2831853f;V q=L.p+V{r*cosf(ph),z,r*sinf(ph)}*L.rad;V d=q-p;float dist=len(d);d=d*(1/dist);
      float cr=dot(n,d);if(cr<=0||dot(ng,d)<=0)continue;float f=1/max(dist*dist,0.01f);
      if(L.type==1){float ac=dot(d*-1.f,L.dir);float x=(ac-L.cosC)/max(1e-4f,L.cosP-L.cosC);x=max(0.f,min(1.f,x));f*=x*x*(3-2*x);if(f<=0)continue;}
      float vis=visible(o,d,max(0.f,dist-L.ign),tri);acc=acc+L.col*(vis*cr*f);}
    E=E+acc*(1.f/nLamp);}
  return E;}

int main(int argc,char**argv){
  // ---- load ----
  auto P=readv<float>("in/pos.bin");NS=readv<float>("in/nor.bin");TM=readv<int>("in/tm.bin");UVp=readv<float>("out/uv.bin");cull=readv<uint8_t>("out/cull.bin");
  NT=P.size()/9;A.resize(NT);E1.resize(NT);E2.resize(NT);GN.resize(NT);
  for(int t=0;t<NT;t++){V a{P[t*9],P[t*9+1],P[t*9+2]},b{P[t*9+3],P[t*9+4],P[t*9+5]},c{P[t*9+6],P[t*9+7],P[t*9+8]};A[t]=a;E1[t]=b-a;E2[t]=c-a;GN[t]=nrm(cross(E1[t],E2[t]));
    V sn{NS[t*9]+NS[t*9+3]+NS[t*9+6],NS[t*9+1]+NS[t*9+4]+NS[t*9+7],NS[t*9+2]+NS[t*9+5]+NS[t*9+8]};if(dot(sn,GN[t])<0)GN[t]=GN[t]*-1.f;}
  auto MB=readv<float>("in/mats.bin");for(size_t i=0;i<MB.size();i+=5)mats.push_back({{MB[i],MB[i+1],MB[i+2]},MB[i+3],MB[i+4]});
  // config
  FILE*cf=fopen(argv[1],"r");char out[256],skyf[256];int nSun,nLamp,nGI,bounces,ds;
  if(fscanf(cf,"%d %d %d %d %d %d %d %s",&W,&H,&nSun,&nLamp,&nGI,&bounces,&ds,out)!=8)return 1;
  if(fscanf(cf,"%f %f %f %f %f %f %f",&sunDir.x,&sunDir.y,&sunDir.z,&sunCol.x,&sunCol.y,&sunCol.z,&sunRad)!=7)return 1;sunDir=nrm(sunDir);
  if(fscanf(cf,"%s %f %f",skyf,&skyMul,&skyClamp)!=3)return 1;
  int nl;if(fscanf(cf,"%d",&nl)!=1)return 1;
  for(int i=0;i<nl;i++){Light L{};if(fscanf(cf,"%d %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f",&L.type,&L.p.x,&L.p.y,&L.p.z,&L.col.x,&L.col.y,&L.col.z,&L.rad,&L.ign,&L.dir.x,&L.dir.y,&L.dir.z,&L.cosC,&L.cosP,&L.w,&L.h,&L.right.x,&L.right.y,&L.right.z,&L.up.x,&L.up.y,&L.up.z)!=22)return 2;
    lights.push_back(L);}
  fclose(cf);
  if(strcmp(skyf,"none")){FILE*sf=fopen(skyf,"rb");int wh[2];if(fread(wh,4,2,sf)){};skyW=wh[0];skyH=wh[1];sky.resize(skyW*skyH*3);if(fread(sky.data(),4,sky.size(),sf)){};fclose(sf);}
  for(int t=0;t<NT;t++)subdiv(t,A[t],A[t]+E1[t],A[t]+E2[t],0);NP=PA.size();fprintf(stderr,"trace prims %d\n",NP);
  build();
  // ---- direct, full resolution ----
  double t0=omp_get_wtime();
  auto TX=rasterize(W,H,1.f);vector<float> Ed(W*H*3,0);vector<uint8_t> valid(W*H,0);long nv=0;
  for(int i=0;i<W*H;i++)if(TX[i].tri>=0){valid[i]=1;nv++;}
  fprintf(stderr,"texels %ld (%.1f%%), raster %.1fs\n",nv,100.0*nv/(W*H),omp_get_wtime()-t0);
  #pragma omp parallel for schedule(dynamic,4096)
  for(int i=0;i<W*H;i++){if(!valid[i])continue;const Tex&x=TX[i];uint32_t rs=hsh(i*2654435761u+7);V p=texPos(x),n=texNor(x);V e=direct(p,n,GN[x.tri],x.tri,rs,nSun,nLamp);Ed[i*3]=e.x;Ed[i*3+1]=e.y;Ed[i*3+2]=e.z;}
  fprintf(stderr,"direct %.1fs\n",omp_get_wtime()-t0);
  // ---- indirect, reduced resolution ----
  int w=W/ds,h=H/ds;auto TL=rasterize(w,h,1.f/ds);vector<float> Ei(w*h*3,0),En(w*h*3,0);vector<uint8_t> lv(w*h,0);vector<float> inside(w*h,0);
  for(int i=0;i<w*h;i++)lv[i]=TL[i].tri>=0;
  auto lookup=[&](int tri,float u,float v)->V{float b0=1-u-v;float px=UVp[tri*6]*b0+UVp[tri*6+2]*u+UVp[tri*6+4]*v,py=UVp[tri*6+1]*b0+UVp[tri*6+3]*u+UVp[tri*6+5]*v;
    int X=min(W-1,max(0,(int)px)),Y=min(H-1,max(0,(int)py));V e{Ed[(Y*W+X)*3],Ed[(Y*W+X)*3+1],Ed[(Y*W+X)*3+2]};
    int x2=min(w-1,max(0,(int)(px/ds))),y2=min(h-1,max(0,(int)(py/ds)));int j=y2*w+x2;e=e+V{Ei[j*3],Ei[j*3+1],Ei[j*3+2]};return e;};
  // fill gaps in Ed so lookups on chart borders are not black
  auto dilate=[&](vector<float>&M,vector<uint8_t>&ok,int ww,int hh,int iters){vector<uint8_t> o2=ok;for(int it=0;it<iters;it++){vector<uint8_t> nx=o2;
      #pragma omp parallel for
      for(int y=0;y<hh;y++)for(int x=0;x<ww;x++){int i=y*ww+x;if(o2[i])continue;float s[3]={0,0,0};int c=0;for(int dy=-1;dy<=1;dy++)for(int dx=-1;dx<=1;dx++){int X=x+dx,Y=y+dy;if(X<0||Y<0||X>=ww||Y>=hh)continue;int j=Y*ww+X;if(!o2[j])continue;for(int k=0;k<3;k++)s[k]+=M[j*3+k];c++;}
        if(c){for(int k=0;k<3;k++)M[i*3+k]=s[k]/c;nx[i]=1;}}o2=nx;}};
  {vector<uint8_t> ok=valid;dilate(Ed,ok,W,H,3);}
  auto gather=[&](const Tex&x,uint32_t rs,int nr,float&insideFrac)->V{V p=texPos(x),n=texNor(x),ng=GN[x.tri];V o=p+ng*0.002f;V t,bb;onb(n,t,bb);
      float sx=r01(rs),sy=r01(rs);V acc{0,0,0};int back=0;
      for(int k=0;k<nr;k++){float a,c;r2(k,sx,sy,a,c);float r=sqrtf(a),ph=c*6.2831853f;V d=nrm(t*(r*cosf(ph))+bb*(r*sinf(ph))+n*sqrtf(max(0.f,1-a)));if(dot(d,ng)<=0)d=nrm(d+ng*(-2*dot(d,ng)));
        Hit hh;if(!trace(o,d,100,hh,x.tri)){acc=acc+skyL(d);continue;}
        const Mat&m=mats[TM[hh.tri]];bool front=dot(GN[hh.tri],d)<0;if(!front&&m.ds<0.5f){back++;continue;}
        acc=acc+mul(m.alb,lookup(hh.tri,hh.u,hh.v))*(1/3.14159265f);}
      insideFrac=(float)back/nr;return acc*(3.14159265f/nr);};
  for(int b=0;b<bounces;b++){
    #pragma omp parallel for schedule(dynamic,512)
    for(int i=0;i<w*h;i++){if(!lv[i])continue;float in;V e=gather(TL[i],hsh(i*747796405u+b*2891336453u+11),nGI,in);inside[i]=in;En[i*3]=e.x;En[i*3+1]=e.y;En[i*3+2]=e.z;}
    fprintf(stderr,"  gather %.1fs\n",omp_get_wtime()-t0);
    // texels mostly inside geometry: replace from neighbours

    // edge-aware denoise (normal + position)
    vector<float> D(w*h*3,0);
    #pragma omp parallel for
    for(int y=0;y<h;y++)for(int xx=0;xx<w;xx++){int i=y*w+xx;if(!lv[i])continue;V p=texPos(TL[i]),n=texNor(TL[i]);float s[3]={0,0,0},ws=0;
      for(int dy=-3;dy<=3;dy++)for(int dx=-3;dx<=3;dx++){int X=xx+dx,Y=y+dy;if(X<0||Y<0||X>=w||Y>=h)continue;int j=Y*w+X;if(!lv[j]||inside[j]>=0.3f)continue;
        V q=texPos(TL[j]),m2=texNor(TL[j]);float nd=dot(n,m2);if(nd<0.9f)continue;float pd=len(q-p);if(pd>0.12f)continue;float wgt=expf(-(dx*dx+dy*dy)/8.f)*nd*nd;for(int k=0;k<3;k++)s[k]+=En[j*3+k]*wgt;ws+=wgt;}
      if(ws>0)for(int k=0;k<3;k++)D[i*3+k]=s[k]/ws;else for(int k=0;k<3;k++)D[i*3+k]=En[i*3+k];}
    Ei=D;fprintf(stderr,"bounce %d %.1fs\n",b+1,omp_get_wtime()-t0);}
  // ---- upsample indirect (edge-aware) and combine ----
  vector<float> Eo(W*H*3,0);vector<uint8_t> fb(W*H,0);
  #pragma omp parallel for schedule(dynamic,4096)
  for(int i=0;i<W*H;i++){if(!valid[i])continue;int X=i%W,Y=i/W;V p=texPos(TX[i]),n=texNor(TX[i]);float fx=(X+.5f)/ds-.5f,fy=(Y+.5f)/ds-.5f;int x0=(int)floorf(fx),y0=(int)floorf(fy);
    float s[3]={0,0,0},ws=0;for(int dy=-1;dy<=2;dy++)for(int dx=-1;dx<=2;dx++){int xx=x0+dx,yy=y0+dy;if(xx<0||yy<0||xx>=w||yy>=h)continue;int j=yy*w+xx;if(!lv[j])continue;
      if(inside[j]>=0.3f)continue;V q=texPos(TL[j]),m2=texNor(TL[j]);float nd=dot(n,m2);if(nd<0.8f)continue;float pd=len(q-p);if(pd>0.08f)continue;float wx=max(0.f,1.5f-fabsf(xx-fx))/1.5f,wy=max(0.f,1.5f-fabsf(yy-fy))/1.5f;float wgt=wx*wy*nd+1e-4f;
      for(int k=0;k<3;k++)s[k]+=Ei[j*3+k]*wgt;ws+=wgt;}
    if(ws>0)for(int k=0;k<3;k++)Eo[i*3+k]=Ed[i*3+k]+s[k]/ws;else{fb[i]=1;for(int k=0;k<3;k++)Eo[i*3+k]=Ed[i*3+k];}}
  // thin surfaces with no indirect sample at reduced resolution: gather at full resolution
  {long nfb=0;for(int i=0;i<W*H;i++)nfb+=fb[i];
   #pragma omp parallel for schedule(dynamic,1024)
   for(int i=0;i<W*H;i++){if(!fb[i])continue;float in;V e=gather(TX[i],hsh(i*2246822519u+5),max(32,nGI/4),in);if(in<0.3f){Eo[i*3]+=e.x;Eo[i*3+1]+=e.y;Eo[i*3+2]+=e.z;}}
   fprintf(stderr,"full-res indirect for %ld thin texels %.1fs\n",nfb,omp_get_wtime()-t0);}
  if(getenv("DBG")){int dt=atoi(getenv("DBG"));int shown=0;float bx=getenv("DBX")?atof(getenv("DBX")):-1;for(int i=0;i<W*H&&shown<3;i++)if(TX[i].tri==dt&&(bx<0||fabsf(texPos(TX[i]).x-bx)<0.006f)){shown++;float in;V e=gather(TX[i],123,256,in);V p=texPos(TX[i]),n=texNor(TX[i]);
    {int X=i%W,Y=i/W;float fx=(X+.5f)/ds-.5f,fy=(Y+.5f)/ds-.5f;int x0=(int)floorf(fx),y0=(int)floorf(fy);for(int dy=-1;dy<=2;dy++)for(int dx=-1;dx<=2;dx++){int xx=x0+dx,yy=y0+dy;int j=yy*w+xx;if(!lv[j])continue;V q=texPos(TL[j]),m2=texNor(TL[j]);
      fprintf(stderr,"   lr %d,%d tri %d Ei %.3f in %.2f nd %.2f pd %.3f\n",xx,yy,TL[j].tri,Ei[j*3],inside[j],dot(texNor(TX[i]),m2),len(q-texPos(TX[i])));}}
    fprintf(stderr,"texel %d,%d fb=%d Ed=%.3f Eo=%.3f gather=%.3f inside=%.2f p=(%.3f %.3f %.3f) n=(%.2f %.2f %.2f) gn=(%.2f %.2f %.2f)\n",i%W,i/W,fb[i],Ed[i*3],Eo[i*3],e.x,in,p.x,p.y,p.z,n.x,n.y,n.z,GN[dt].x,GN[dt].y,GN[dt].z);}
    if(!shown)fprintf(stderr,"tri %d has no texels\n",dt);}
  {vector<uint8_t> ok=valid;dilate(Eo,ok,W,H,6);}
  FILE*fo=fopen(out,"wb");fwrite(Eo.data(),4,Eo.size(),fo);fclose(fo);fprintf(stderr,"done %.1fs\n",omp_get_wtime()-t0);
}
