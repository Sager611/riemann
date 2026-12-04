import json,sys
p=sys.argv[1]; D=json.load(open(p)); D.pop('far',None); D['note']='far pairs dropped (regenerate with pool3.py)'; json.dump(D,open(p,'w')); print(len(D['unit']))