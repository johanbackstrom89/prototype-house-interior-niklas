// Own light-map unwrapper: grows planar charts over adjacent triangles with similar normals,
// projects each chart onto its plane and shelf-packs all charts into one W x H atlas.
// in/pos.bin (float xyz per corner), in/counts.txt ; out/uv.bin (float u,v pixel coords per corner)
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <unordered_map>
#include <algorithm>
#include <cstdint>
using namespace std;
struct V3{double x,y,z;};
static V3 sub(V3 a,V3 b){return{a.x-b.x,a.y-b.y,a.z-b.z};}
static V3 cross(V3 a,V3 b){return{a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
static double dot(V3 a,V3 b){return a.x*b.x+a.y*b.y+a.z*b.z;}
static double len(V3 a){return sqrt(dot(a,a));}
static V3 nrm(V3 a){double l=len(a);return l>1e-12?V3{a.x/l,a.y/l,a.z/l}:V3{0,1,0};}
struct Chart{vector<int> tris;V3 n,u,v;double minu,minv,w,h;int px,py,pw,ph;};
static vector<float> readf(const char*f){FILE*fp=fopen(f,"rb");fseek(fp,0,SEEK_END);long n=ftell(fp);fseek(fp,0,SEEK_SET);vector<float>v(n/4);if(fread(v.data(),4,v.size(),fp)){};fclose(fp);return v;}

int main(int argc,char**argv){
  const int W=atoi(argv[1]),H=atoi(argv[2]);const int PAD=3;const double MINT=4;// thin faces get at least MINT texels across
  auto P=readf("in/pos.bin");vector<int> counts;FILE*fc=fopen("in/counts.txt","r");int c;while(fscanf(fc,"%d",&c)==1)counts.push_back(c);fclose(fc);
  size_t NT=P.size()/9;auto pt=[&](size_t t,int k){const float*p=&P[(t*3+k)*3];return V3{p[0],p[1],p[2]};};
  vector<Chart> charts;vector<int> chartOf(NT,-1);
  vector<V3> tn(NT);vector<double> ta(NT);double area=0;
  for(size_t t=0;t<NT;t++){V3 cr=cross(sub(pt(t,1),pt(t,0)),sub(pt(t,2),pt(t,0)));ta[t]=len(cr)*.5;tn[t]=nrm(cr);area+=ta[t];}
  fprintf(stderr,"triangles %zu, area %.1f m2\n",NT,area);
  // faces never seen from inside (facade, top of ceiling, underside of floor) get no texels
  vector<uint8_t> cull(NT,0);size_t nc=0;double ca=0;
  for(size_t t=0;t<NT;t++){V3 a=pt(t,0),b=pt(t,1),c3=pt(t,2);V3 g{(a.x+b.x+c3.x)/3,(a.y+b.y+c3.y)/3,(a.z+b.z+c3.z)/3};
    if(g.x<-0.07||g.x>14.07||g.z<-0.07||g.z>9.07||g.y>2.72||g.y<-0.02){cull[t]=1;chartOf[t]=-2;nc++;ca+=ta[t];}}
  fprintf(stderr,"culled %zu tris, %.1f m2\n",nc,ca);
  // charts per mesh
  size_t off=0;
  for(size_t m=0;m<counts.size();m++){size_t t0=off/3,t1=(off+counts[m])/3;off+=counts[m];
    unordered_map<uint64_t,int> vid;auto key=[&](V3 p){long long a=llround(p.x*1e4),b=llround(p.y*1e4),c2=llround(p.z*1e4);return (uint64_t)((a*73856093)^(b*19349663)^(c2*83492791));};
    vector<int> cv((t1-t0)*3);
    for(size_t t=t0;t<t1;t++)for(int k=0;k<3;k++){uint64_t h=key(pt(t,k));auto it=vid.find(h);int id;if(it==vid.end()){id=vid.size();vid[h]=id;}else id=it->second;cv[(t-t0)*3+k]=id;}
    unordered_map<uint64_t,vector<int>> edges;auto ek=[](int a,int b){if(a>b)swap(a,b);return ((uint64_t)a<<32)|(uint32_t)b;};
    for(size_t t=t0;t<t1;t++)for(int k=0;k<3;k++)edges[ek(cv[(t-t0)*3+k],cv[(t-t0)*3+(k+1)%3])].push_back(t);
    vector<size_t> order;for(size_t t=t0;t<t1;t++)order.push_back(t);sort(order.begin(),order.end(),[&](size_t a,size_t b){return ta[a]>ta[b];});
    for(size_t s:order){if(chartOf[s]!=-1)continue;Chart ch;int ci=charts.size();V3 seed=tn[s],sum{0,0,0};vector<size_t> q{s};chartOf[s]=ci;
      V3 bu=fabs(seed.y)<0.9?nrm(cross(V3{0,1,0},seed)):V3{1,0,0};V3 bv=nrm(cross(seed,bu));double bx0=1e30,by0=1e30,bx1=-1e30,by1=-1e30,asum=ta[s];
      for(int k=0;k<3;k++){V3 p=pt(s,k);double x=dot(p,bu),y=dot(p,bv);bx0=min(bx0,x);by0=min(by0,y);bx1=max(bx1,x);by1=max(by1,y);}
      while(!q.empty()){size_t t=q.back();q.pop_back();ch.tris.push_back(t);sum={sum.x+tn[t].x*ta[t],sum.y+tn[t].y*ta[t],sum.z+tn[t].z*ta[t]};
        for(int k=0;k<3;k++){auto&nb=edges[ek(cv[(t-t0)*3+k],cv[(t-t0)*3+(k+1)%3])];for(int o:nb){if(chartOf[o]!=-1)continue;if(ta[o]<1e-12){chartOf[o]=ci;ch.tris.push_back(o);continue;}
            if(dot(tn[o],seed)>0.82&&dot(tn[o],nrm(sum))>0.86){double x0=bx0,y0=by0,x1=bx1,y1=by1;for(int k=0;k<3;k++){V3 p=pt(o,k);double x=dot(p,bu),y=dot(p,bv);x0=min(x0,x);y0=min(y0,y);x1=max(x1,x);y1=max(y1,y);}
              if((x1-x0)*(y1-y0)>2.5*(asum+ta[o])+0.002)continue;bx0=x0;by0=y0;bx1=x1;by1=y1;asum+=ta[o];chartOf[o]=ci;q.push_back(o);}}}}
      ch.n=dot(sum,sum)>1e-20?nrm(sum):seed;charts.push_back(ch);}
  }
  // project charts
  for(auto&ch:charts){V3 n=ch.n;V3 up=fabs(n.y)<0.9?V3{0,1,0}:V3{1,0,0};
    if(fabs(n.y)<0.9){ch.u=nrm(cross(up,n));ch.v=nrm(cross(n,ch.u));}else{ch.u={1,0,0};ch.v=nrm(cross(n,ch.u));}
    double a=1e30,b=1e30,A=-1e30,B=-1e30;for(int t:ch.tris)for(int k=0;k<3;k++){V3 p=pt(t,k);double x=dot(p,ch.u),y=dot(p,ch.v);a=min(a,x);b=min(b,y);A=max(A,x);B=max(B,y);}
    ch.minu=a;ch.minv=b;ch.w=A-a;ch.h=B-b;}
  // shelf pack with binary search on texels-per-meter
  // skyline bottom-left packer with 90 degree rotation
  vector<char> rot(charts.size(),0);
  auto pack=[&](double tpu,bool commit)->bool{vector<int> idx(charts.size());for(size_t i=0;i<idx.size();i++)idx[i]=i;
    vector<int> pw(charts.size()),ph(charts.size());for(size_t i=0;i<charts.size();i++){pw[i]=(int)ceil(max(MINT,charts[i].w*tpu))+2*PAD;ph[i]=(int)ceil(max(MINT,charts[i].h*tpu))+2*PAD;}
    sort(idx.begin(),idx.end(),[&](int a,int b){int ma=max(pw[a],ph[a]),mb=max(pw[b],ph[b]);return ma!=mb?ma>mb:min(pw[a],ph[a])>min(pw[b],ph[b]);});
    struct Seg{int x,y,w;};vector<Seg> sky{{4,0,W-4}};
    for(int i:idx){int bestY=1<<30,bestX=0,bestS=-1,bw=0,bh=0;char br=0;
      for(int r=0;r<2;r++){int w=r?ph[i]:pw[i],h=r?pw[i]:ph[i];
        for(size_t s=0;s<sky.size();s++){int x=sky[s].x;if(x+w>W)break;int y=0,rem=w;size_t k=s;while(rem>0&&k<sky.size()){y=max(y,sky[k].y);rem-=sky[k].w;k++;}
          if(rem>0||y+h>H)continue;if(y+h<bestY||(y+h==bestY&&x<bestX)){bestY=y+h;bestX=x;bestS=s;bw=w;bh=h;br=r;}}}
      if(bestS<0)return false;int y=bestY-bh;
      if(commit){charts[i].px=bestX;charts[i].py=y;charts[i].pw=bw;charts[i].ph=bh;rot[i]=br;}
      // update skyline
      vector<Seg> ns;ns.reserve(sky.size()+2);int x0=bestX,x1=bestX+bw;
      for(auto&sg:sky){int a=sg.x,b2=sg.x+sg.w;if(b2<=x0||a>=x1){ns.push_back(sg);continue;}if(a<x0)ns.push_back({a,sg.y,x0-a});if(a<=x0||ns.empty()||ns.back().x!=x0)if(a<=x0||true){} if(b2>x1)ns.push_back({x1,sg.y,b2-x1});}
      // insert new segment in order
      vector<Seg> out;bool ins=false;for(auto&sg:ns){if(!ins&&sg.x>x0){out.push_back({x0,bestY,bw});ins=true;}out.push_back(sg);}if(!ins)out.push_back({x0,bestY,bw});
      sky.clear();for(auto&sg:out){if(!sky.empty()&&sky.back().y==sg.y&&sky.back().x+sky.back().w==sg.x)sky.back().w+=sg.w;else sky.push_back(sg);}}
    return true;};
  double lo=1,hi=400;for(int it=0;it<18;it++){double mid=(lo+hi)/2;if(pack(mid,false))lo=mid;else hi=mid;}
  double tpu=lo*0.995;pack(tpu,true);
  fprintf(stderr,"charts %zu, texels per meter %.1f (texel %.1f mm)\n",charts.size(),tpu,1000/tpu);
  {vector<uint8_t> occ((size_t)W*H,0);long ov=0,oob=0;for(auto&ch:charts){for(int y=ch.py;y<ch.py+ch.ph;y++)for(int x=ch.px;x<ch.px+ch.pw;x++){if(x<0||y<0||x>=W||y>=H){oob++;continue;}if(occ[(size_t)y*W+x])ov++;occ[(size_t)y*W+x]=1;}}fprintf(stderr,"overlap px %ld, out of bounds px %ld\n",ov,oob);}
  vector<float> uv(NT*6);
  for(auto&ch:charts)for(int t:ch.tris)for(int k=0;k<3;k++){V3 p=pt(t,k);double su=ch.w>1e-9?max(tpu,MINT/ch.w):0,sv=ch.h>1e-9?max(tpu,MINT/ch.h):0;double lu=(dot(p,ch.u)-ch.minu)*su,lv=(dot(p,ch.v)-ch.minv)*sv;size_t ci=&ch-&charts[0];if(rot[ci]){double tt=lu;lu=lv;lv=tt;}uv[(t*3+k)*2]=ch.px+PAD+lu;uv[(t*3+k)*2+1]=ch.py+PAD+lv;}
  for(size_t t=0;t<NT;t++)if(cull[t])for(int k=0;k<3;k++){uv[(t*3+k)*2]=1.5f;uv[(t*3+k)*2+1]=1.5f;}
  FILE*fq=fopen("out/cull.bin","wb");fwrite(cull.data(),1,NT,fq);fclose(fq);
  FILE*fo=fopen("out/uv.bin","wb");fwrite(uv.data(),4,uv.size(),fo);fclose(fo);
  FILE*fa=fopen("out/atlas.txt","w");fprintf(fa,"%d %d %f\n",W,H,tpu);fclose(fa);
}
