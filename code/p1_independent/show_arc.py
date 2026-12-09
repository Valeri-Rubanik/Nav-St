import json,sys
for l in open(sys.argv[1]):
    if '{' in l:
        r=json.loads(l[l.index('{'):]); print(r['dir'],r['k'],'%.5f %.4f %.3f ds=%.1e rel=%.1e ta=%.3f res=%.0e'%(r['alpha'],r['M'],r['n'],r['ds'],r['rel_db'],r['ta'],r['res']))
    else: print(l.strip())
