# every library that PySCF, numpy, scipy, tblite and cffi load on Windows: is each thing it asks for really in the kit?
import pefile,glob,os,sys
pefile.MAX_SYMBOL_EXPORT_COUNT=10**6
R=sys.argv[1]; import subprocess
WIN=set('kernel32 msvcrt user32 advapi32 ws2_32 ntdll shell32 ole32 oleaut32 bcrypt gdi32 psapi dbghelp shlwapi crypt32 secur32 iphlpapi rpcrt4 version winmm userenv powrprof pdh wtsapi32 mswsock comdlg32 normaliz ncrypt'.split())
have={}
for f in glob.glob(R+'/**/*.dll',recursive=True):
    if 'test-files' not in f: have.setdefault(os.path.basename(f).lower(),f)
todo=[f for f in glob.glob(R+'/**/*.pyd',recursive=True)+glob.glob(R+'/**/site-packages/**/*.dll',recursive=True) if 'test-files' not in f]+[f for f in have.values() if os.path.basename(f).lower().startswith(('mkl_','libtblite','tblite','libxc','xc.','libcint'))]
seen=set();miss={}
while todo:
    f=todo.pop()
    if f in seen: continue
    seen.add(f);p=pefile.PE(f,fast_load=True);p.parse_data_directories([1,13])
    for d in list(getattr(p,'DIRECTORY_ENTRY_IMPORT',[])):
        n=d.dll.decode().lower();s=n.rsplit('.',1)[0]
        if s in WIN or n.startswith(('api-ms','ext-ms')): continue
        if n in have:
            todo.append(have[n]); q=pefile.PE(have[n],fast_load=True);q.parse_data_directories([0]); ex={e.name for e in getattr(getattr(q,'DIRECTORY_ENTRY_EXPORT',None),'symbols',[])}
            gone=[i.name.decode() for i in d.imports if i.name and i.name not in ex]
            if gone and not n.startswith(('ucrtbase','python')): miss.setdefault((n,'functions'),[]).append((os.path.basename(f),gone[:4]))
        else: miss.setdefault(n,[]).append(os.path.basename(f))
print(len(seen),'files checked | missing:',{k:(len(v),v[:3]) for k,v in miss.items()} or 'nothing')
