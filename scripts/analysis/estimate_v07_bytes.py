import os
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
import bundle

def min_bytes(cpp_code: str) -> int:
    s = bundle.strip_cpp_comments(cpp_code)
    lines = [bundle.compact_code_line(ln) for ln in s.splitlines()]
    lines = [ln for ln in lines if ln]
    return len(("\n".join(lines) + "\n").encode("utf-8"))

with open(os.path.join(ROOT, "submit", "history", "solution_v06.cpp"), "rb") as f:
    v06_bytes = len(f.read())

with open(os.path.join(ROOT, "src", "solver.hpp"), "r", encoding="utf-8") as f:
    solver_src = f.read()

# Measure exact minified bytes of selective_eject25 in src/solver.hpp
i0 = solver_src.index("bool selective_eject25(")
i1 = solver_src.index("inline Vi solve_impl(", i0)
eject_code = solver_src[i0:i1]
eject_bytes = min_bytes(eject_code)

# Measure exact minified bytes of each candidate v07 component (cleanly written C++17)
comp_l1 = r"""
struct FlatCand{uint16_t v;u32 sr;};
struct FlatCandLists{
    static constexpr int MAX_C=48;
    std::vector<FlatCand> out_arr,in_arr;
    std::array<uint8_t,512> out_sz,in_sz;
    void build(const Ctx& ctx){
        int N=ctx.N,st=ctx.st;const u32* SR=ctx.SR.data();
        out_arr.resize(std::size_t(N+1)*MAX_C);in_arr.resize(std::size_t(N+1)*MAX_C);
        out_sz.fill(0);in_sz.fill(0);
        for(int u=1;u<=N;++u){
            int k=0;FlatCand* dst=out_arr.data()+u*MAX_C;
            for(int v:ctx.cand_out[u]){if(k>=MAX_C)break;dst[k++]={uint16_t(v),SR[u*st+v]};}
            out_sz[u]=uint8_t(k);k=0;dst=in_arr.data()+u*MAX_C;
            for(int v:ctx.cand_in[u]){if(k>=MAX_C)break;dst[k++]={uint16_t(v),SR[v*st+u]};}
            in_sz[u]=uint8_t(k);
        }
    }
};
u32 csr[512];
void rebuild_csr(int lo,int hi,const Vi& pi,const u32* sr,int st){for(int t=lo;t<=hi;++t)csr[t]=sr[pi[t]*st+pi[t+1]];}
"""

comp_eq4 = r"""
inline i64 eq4_dC(const StateAux& aux,int a,int b,int L)const noexcept{
    i64 OX=aux.pO[a+L-1]-aux.pO[a-1],PX=aux.pP[a+L-1]-aux.pP[a-1];
    i64 OM=aux.pO[b-1]-aux.pO[a+L-1],PM=aux.pP[b-1]-aux.pP[a+L-1];
    i64 OY=aux.pO[b+L-1]-aux.pO[b-1],PY=aux.pP[b+L-1]-aux.pP[b-1];
    return (OY-OX)*PM+OM*(PX-PY)+(OY*PX-OX*PY);
}
inline bool feas_eq4(const Vi& pi,int a,int b,int L)const noexcept{
    int d=b-a;const int *Lp=L_.data(),*Rp=Rb.data();
    for(int i=0;i<L;++i)if(a+i+d>Rp[pi[a+i]]||b+i-d<Lp[pi[b+i]])return false;
    if(has_dag){
        Bs DX,AY;
        for(int i=0;i<L;++i){DX|=desc[pi[a+i]];AY|=anc[pi[b+i]];}
        for(int i=0;i<L;++i)if(DX.test(pi[b+i]))return false;
        for(int t=a+L;t<b;++t){int w=pi[t];if(DX.test(w)||AY.test(w))return false;}
    }
    return true;
}
inline void apply_eq4(Vi& pi,int a,int b,int L,const std::vector<i64>& O,const std::vector<i64>& Pi)noexcept{
    for(int i=0;i<L;++i)std::swap(pi[a+i],pi[b+i]);
    rebuild(a,b+L-1,pi,O,Pi);
}
void eq4_sa_branch(){
    int L=r.rng(2,min(4,N/3)),a0=(nw>0&&r.u(2)==0)?clamp(wpos[r.u(u32(nw))]+1,1,N-L+1):r.rng(1,N-L+1),b0=-1;
    u32 m4=r.u(4);
    if(m4<2&&a0>1&&!cand_out[pi[a0-1]].empty())b0=aux.pos[r.pick_cand(cand_out[pi[a0-1]])];
    else if(m4==2&&a0+L<=N&&!cand_in[pi[a0+L]].empty())b0=aux.pos[r.pick_cand(cand_in[pi[a0+L]])]-L+1;
    if(b0<1||b0+L-1>N){int lo=max(1,a0-32),hi=min(N-L+1,a0+32);if(lo<=hi)b0=r.rng(lo,hi);}
    if(b0>=1&&b0+L-1<=N){int a=min(a0,b0),b=max(a0,b0);if(a+L<b){mt=3;mi=a;mj=b;mk=L;}}
    u32 x1=sr[pi[a-1]*st+pi[b]],x2=sr[pi[b+L-1]*st+pi[a+L]],x3=sr[pi[b-1]*st+pi[a]],x4=sr[pi[a+L-1]*st+pi[b+L]];
    u32 y1=sr[pi[a-1]*st+pi[a]],y2=sr[pi[a+L-1]*st+pi[a+L]],y3=sr[pi[b-1]*st+pi[b]],y4=sr[pi[b+L-1]*st+pi[b+L]];
    dG=i64((x1>>10U)+(x2>>10U)+(x3>>10U)+(x4>>10U))-i64((y1>>10U)+(y2>>10U)+(y3>>10U)+(y4>>10U));
    dE=i64((x1&1023U)+(x2&1023U)+(x3&1023U)+(x4&1023U))-i64((y1&1023U)+(y2&1023U)+(y3&1023U)+(y4&1023U));
}
"""

comp_cyc3 = r"""
inline i64 cyc3_dC(const StateAux& aux,const Vi& pi,int a,int b,int c,int dir)const noexcept{
    int u=pi[a],v=pi[b],w=pi[c],x=dir?v:w,y=dir?w:u,z=dir?u:v;
    i64 O1=aux.pO[b-1]-aux.pO[a],P1=aux.pP[b-1]-aux.pP[a],O2=aux.pO[c-1]-aux.pO[b],P2=aux.pP[c-1]-aux.pP[b];
    return (O_[x]-O_[u])*P1-O1*(Pi_[x]-Pi_[u])+O2*(Pi_[z]-Pi_[w])-(O_[z]-O_[w])*P2
          +(O_[x]*Pi_[y]+O_[x]*Pi_[z]+O_[y]*Pi_[z])-(O_[u]*Pi_[v]+O_[u]*Pi_[w]+O_[v]*Pi_[w]);
}
inline bool feas_cyc3(const Vi& pi,int a,int b,int c,int dir)const noexcept{
    int u=pi[a],v=pi[b],w=pi[c],x=dir?v:w,y=dir?w:u,z=dir?u:v;
    if(a<L[x]||a>Rb[x]||b<L[y]||b>Rb[y]||c<L[z]||c>Rb[z])return false;
    if(!has_dag)return true;
    const auto &ax=anc[x],&ay=anc[y],&dy=desc[y],&dz=desc[z];
    if(ax.test(y)||ax.test(z)||ay.test(z))return false;
    for(int t=a+1;t<b;++t){int m=pi[t];if(ax.test(m)||dy.test(m)||dz.test(m))return false;}
    for(int t=b+1;t<c;++t){int m=pi[t];if(ax.test(m)||ay.test(m)||dz.test(m))return false;}
    return true;
}
inline void apply_cyc3(Vi& pi,int a,int b,int c,int dir,const std::vector<i64>& O,const std::vector<i64>& Pi)noexcept{
    int u=pi[a],v=pi[b],w=pi[c],x=dir?v:w,y=dir?w:u,z=dir?u:v;
    pi[a]=x;pi[b]=y;pi[c]=z;pos[x]=a;pos[y]=b;pos[z]=c;
    i64 dO1=O[x]-O[u],dP1=Pi[x]-Pi[u],dO2=dO1+O[y]-O[v],dP2=dP1+Pi[y]-Pi[v];
    for(int t=a;t<b;++t){pO[t]+=dO1;pP[t]+=dP1;}
    for(int t=b;t<c;++t){pO[t]+=dO2;pP[t]+=dP2;}
}
void cyc3_and_i0_branch(){
    if(r.u(16)==0&&!cand_in[pi[1]].empty()){int k=aux.pos[r.pick_cand(cand_in[pi[1]])];if(k>=2){int j=(k<N&&!cand_in[pi[k+1]].empty()&&r.u(2)==0)?aux.pos[r.pick_cand(cand_in[pi[k+1]])]:r.rng(1,k-1);if(j>=1&&j<k){mt=1;mi=0;mj=j;mk=k;}}}
    int p1=(nw>0&&r.u(2)==0)?wpos[r.u(u32(nw))]:aux.pos[mov[r.u(u32(nm))]],p2=-1,p3=-1;
    if(p1>1&&!cand_out[pi[p1-1]].empty())p2=aux.pos[r.pick_cand(cand_out[pi[p1-1]])];
    if(p2>1&&p2!=p1&&!cand_out[pi[p2-1]].empty())p3=aux.pos[r.pick_cand(cand_out[pi[p2-1]])];
    if(p2<1||p2==p1)p2=clamp(p1+r.rng(-32,32),1,N);
    if(p3<1||p3==p1||p3==p2)p3=clamp(p2+r.rng(-32,32),1,N);
    int a=p1,b=p2,c=p3;if(a>b)swap(a,b);if(b>c)swap(b,c);if(a>b)swap(a,b);
    if(a>=1&&c<=N&&a+1<b&&b+1<c){
        int dir=int(r.next_u64()&1ULL);
        if(a==p1)dir=(c==p2)?0:1;else if(b==p1)dir=(a==p2)?0:1;else if(c==p1)dir=(b==p2)?0:1;
        mt=4;mi=a;mj=b;mk=c;ml=dir;
    }
}
"""

comp_gap = r"""
double G_ap=0.0;for(int u=1;u<=N;++u)if(match_next[u]>0)G_ap+=double(SR[u*st+match_next[u]]>>10U)*1e-3;
double g_ref=max(g_seed,0.85*G_ap);
"""

comp_hm = r"""
double Tm=0.35*eff_dmed,r1=Tm/T0,r2=T1/Tm;
if(hot_melt){if(pr<0.15)T=T0*std::pow(r1,pr/0.15);else T=Tm*std::pow(r2,(pr-0.15)/0.85);}
"""

comp_2x2s = r"""
Vi seed_pi=bpi;EvalMetrics seed_m=bm;
ctx.run_sa(cpi,cm,bpi,bm,seed_pi,seed_m,r,2.15,true,0.42,0.0045);
Vi cpi2=seed_pi;EvalMetrics cm2=seed_m;
ctx.run_sa(cpi2,cm2,bpi,bm,seed_pi,seed_m,r,4.24,true,0.42,0.0045);
"""

with open(os.path.join(ROOT, "scripts", "analysis", "probe_v07_q3_q5.cpp"), "r", encoding="utf-8") as f:
    q35_src = f.read()
a0 = q35_src.index("static void run_chain_alns_microsa(")
a1 = q35_src.index("int main(", a0)
alns_bytes = min_bytes(q35_src[a0:a1])

print(f"v06 minified baseline       : {v06_bytes:6d} / 65,535 bytes ({100*v06_bytes/65535:.1f}%)")
print(f"Cut selective_eject25       : {-eject_bytes:+6d} bytes -> {v06_bytes - eject_bytes:6d} B (headroom below 60KB: {60000 - (v06_bytes - eject_bytes)} B)")
print(f"+ L1 cur_sr + FlatCand      : {min_bytes(comp_l1):+6d} bytes")
print(f"+ Eq4 (L1=L2, O(1))         : {min_bytes(comp_eq4):+6d} bytes")
print(f"+ 3-Cycle + Dir3Opt i=0     : {min_bytes(comp_cyc3):+6d} bytes")
print(f"+ G_ap_match fix            : {min_bytes(comp_gap):+6d} bytes")
print(f"+ Hot-Melt 2-stage T        : {min_bytes(comp_hm):+6d} bytes")
print(f"+ 2-Start SA Portfolio      : {min_bytes(comp_2x2s):+6d} bytes")
print(f"+ Chain-ALNS + 25ms MicroSA : {alns_bytes:+6d} bytes")
