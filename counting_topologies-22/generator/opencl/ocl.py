"""Minimal OpenCL 1.2 host, GPU devices only. No CPU fallback."""
import ctypes as C,sys,os,time
from array import array
from pathlib import Path
U=C.c_uint;P=C.c_void_p;Z=C.c_size_t;L=C.c_uint64;I=C.c_int;B=C.byref
lib=C.WinDLL('OpenCL.dll') if os.name=='nt' else C.CDLL('libOpenCL.so.1')
def fun(n,ret,*types):
    a=getattr(lib,'cl'+n)
    a.restype=ret;a.argtypes=types
    return a
def ok(v):
    if v:raise RuntimeError('OpenCL error %d'%v)
def make(n,*args):
    e=I()
    p=fun(n,P,*[x for x,_ in args],P)(*[v for _,v in args],B(e))
    ok(e.value)
    if not p:raise RuntimeError(n+' returned NULL')
    return p
devinfo=fun('GetDeviceInfo',I,P,U,Z,P,P)
def info(d,i):
    v=C.create_string_buffer(2048);ok(devinfo(d,i,C.sizeof(v),v,None))
    return v.value.decode(errors='replace').strip()
def field(d,i,t=U):
    v=t();ok(devinfo(d,i,C.sizeof(v),B(v),None))
    return v.value
class GPU:
    def __init__(self,match=''):
        platforms=(P*16)();n=U()
        ok(fun('GetPlatformIDs',I,U,P,P)(16,platforms,B(n)))
        options=[]
        for p in platforms[:n.value]:
            d=(P*16)();m=U()
            rc=fun('GetDeviceIDs',I,P,L,U,P,P)(p,4,16,d,B(m))
            if rc==-1:continue
            ok(rc)
            for v in d[:m.value]:
                if not (field(v,0x1000,L)&4):continue
                name=info(v,0x102B);vendor=info(v,0x102C);ver=info(v,0x102D)
                if match.lower() not in (vendor+' '+name).lower():continue
                options.append((field(v,0x1002),vendor,name,ver,v))
        if not options:raise RuntimeError('No matching CL_DEVICE_TYPE_GPU device')
        units,vendor,name,ver,self.d=max(options)
        assert field(self.d,0x1027)==1 and field(self.d,0x1026)==1
        self.name=vendor+' '+name
        self.log={'name':self.name,'driver':ver,'units':units,'global_bytes':field(self.d,0x101F,L)}
        print(self.log,flush=True)
        self.ctx=make('CreateContext',(P,None),(U,1),(P,B(P(self.d))),(P,None),(P,None))
        self.q=make('CreateCommandQueue',(P,self.ctx),(P,self.d),(L,2))
        self.bufs=[];self.kernels=[];self.events=[]
    def program(self,code,opts=''):
        b=C.c_char_p(code.encode())
        self.pr=make('CreateProgramWithSource',(P,self.ctx),(U,1),(P,B(b)),(P,None))
        rc=fun('BuildProgram',I,P,U,P,C.c_char_p,P,P)(self.pr,1,B(P(self.d)),('-cl-std=CL1.2 '+opts).encode(),None,None)
        if rc:
            msg=C.create_string_buffer(16384)
            fun('GetProgramBuildInfo',I,P,P,U,Z,P,P)(self.pr,self.d,0x1183,C.sizeof(msg),msg,None)
            raise RuntimeError(msg.value.decode(errors='replace'))
    def buffer(self,a,readonly=False):
        assert a.itemsize==4
        ptr=make('CreateBuffer',(P,self.ctx),(L,32+(4 if readonly else 1)),(Z,len(a)*4),(P,a.buffer_info()[0]))
        self.bufs.append(ptr)
        return P(ptr)
    def read(self,b,a):
        ok(fun('EnqueueReadBuffer',I,P,P,U,Z,Z,P,U,P,P)(self.q,b,1,0,len(a)*4,a.buffer_info()[0],0,None,None))
    def write(self,b,a):
        ok(fun('EnqueueWriteBuffer',I,P,P,U,Z,Z,P,U,P,P)(self.q,b,1,0,len(a)*4,a.buffer_info()[0],0,None,None))
    def reserve(self,nbytes):
        ptr=make('CreateBuffer',(P,self.ctx),(L,1),(Z,nbytes),(P,None))
        self.bufs.append(ptr)
        return P(ptr)
    def kernel(self,name):
        k=make('CreateKernel',(P,self.pr),(C.c_char_p,name.encode()))
        self.kernels.append(k)
        return k
    def run(self,k,groups,local,*args):
        assert groups>0
        for j,x in enumerate(args):
            if isinstance(x,int):x=U(x)
            ok(setarg(k,j,C.sizeof(x),B(x)))
        evt=P()
        ok(enqueue(self.q,k,1,None,B(Z(groups*local)),B(Z(local)),0,None,B(evt)))
        self.events.append(evt)
    def timings(self):
        ok(fun('Finish',I,P)(self.q))
        t=0
        for evt in self.events:
            a=L();b=L()
            ok(stamp(evt,0x1282,8,B(a),None));ok(stamp(evt,0x1283,8,B(b),None))
            t+=b.value-a.value
            ok(fun('ReleaseEvent',I,P)(evt))
        self.events=[]
        return t*1e-9
    def close(self):
        for h in self.kernels:ok(fun('ReleaseKernel',I,P)(h))
        for h in self.bufs:ok(fun('ReleaseMemObject',I,P)(h))
        ok(fun('ReleaseProgram',I,P)(self.pr))
        ok(fun('ReleaseCommandQueue',I,P)(self.q))
        ok(fun('ReleaseContext',I,P)(self.ctx))
setarg=fun('SetKernelArg',I,P,U,Z,P)
enqueue=fun('EnqueueNDRangeKernel',I,P,P,U,P,P,P,U,P,P)
stamp=fun('GetEventProfilingInfo',I,P,U,Z,P,P)
if __name__=='__main__':GPU(sys.argv[1]if len(sys.argv)>1 else '')
