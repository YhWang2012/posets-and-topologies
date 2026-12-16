from eleven import *
from five_table import release
labels=[(2,0,0),(0,2,0),(1,0,1),(1,1,0),(1,0,0),(0,1,0),(0,0,0)]
def make2():
    s=kern
    s=s.replace('tab+6*(pos+start)','tab+4*(pos+start)').replace('v[5]<<32)|v[4]','v[3]<<32)|v[2]').replace('k=((k<<32)|v[3])','k=((k<<32)|v[1])')
    start=s.index('        ulong ax=')
    end=s.index('    }\n    barrier(CLK_LOCAL_MEM_FENCE);\n    for(uint j=lane;j<CATS',start)
    return s[:start]+r"""
        uint ax=0;
        for(uint i=0;i<N;i++){
            uint h=ids[i];
            if(!(h&~c))ax+=f[a^h];
        }
        atom_add(&bins[offset],(ulong)ha);
        atom_add(&bins[offset+1],(ulong)hc);
        atom_add(&bins[offset+2],(ulong)da*dv);
        atom_add(&bins[offset+3],(ulong)dc*da+ax);
        atom_add(&bins[offset+4],(ulong)da);
        atom_add(&bins[offset+5],(ulong)dc);
        atom_add(&bins[offset+6],(ulong)1);
"""+s[end:]
def pairdata(m):
    if m==10:
        records=array('I');tab=array('I')
        with open('atlas10.bin','rb')as fp:records.fromfile(fp,13*2567284)
        with open('K107.bin','rb')as fp:tab.fromfile(fp,4*2567284)
        assert len(records)==13*2567284 and len(tab)==4*2567284
        return records,tab
    records=array('I',map(int,Path(f'atlas{m}.tsv').read_text().split()))
    n=len(records)//(m+3)
    tab=array('I',[0])*(4*n)
    for line in Path(f'mixed{m}7.out').read_text().splitlines():
        a,b,j,w,h=map(int,line.split())
        assert a==m and b==7 and records[j*(m+3)+2]==w
        tab[4*j+1]=h&0xffffffff;tab[4*j+2]=h>>32&0xffffffff;tab[4*j+3]=h>>64
    return records,tab
def main(m,g,p,q):
    d,t=pairdata(m);step=32768;n=len(t)//4;bins=847
    a=g.buffer(d,True);k=g.buffer(t,True);ps=g.buffer(array('I',primes),True)
    tmp=g.reserve(8*step*bins);wt=g.reserve(4*step*5)
    out=array('I',[0])*(5*bins);z=g.buffer(out)
    seconds=0
    for i in range(0,n,step):
        r=min(n-i,step)
        g.run(p,r,128,a,k,ps,tmp,wt,i,m,r)
        g.run(q,5*bins,128,tmp,wt,ps,z,r)
        seconds+=g.timings()
    g.read(z,out);release(g)
    print('m',m,'kernel seconds',seconds,flush=True)
    compact=array('I')
    for mod in range(5):
        for b in range(m+1):
            for d in range(m+1):
                j=mod*bins+(b*11+d)*len(labels)
                compact.extend(out[j:j+len(labels)])
    seen=aggregate(m,7,compact,labels,True,1)
    if m==10:save('ten7',compact,seen)
if __name__=='__main__':
    g=GPU('NVIDIA');g.program(make2());p=g.kernel('profiles');q=g.kernel('sumBins')
    for arg in sys.argv[1:]:main(int(arg),g,p,q)
    g.close()
