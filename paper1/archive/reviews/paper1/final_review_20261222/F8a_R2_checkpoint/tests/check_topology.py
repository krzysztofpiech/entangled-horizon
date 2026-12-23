"""Mutation tests for the real R2 writer with synthetic data. Never use as a certificate."""
from pathlib import Path
import importlib.util
import sys
def load(name,source):
    spec=importlib.util.spec_from_file_location(name,source)
    mod=importlib.util.module_from_spec(spec)
    sys.modules[name]=mod
    spec.loader.exec_module(mod)
    return mod
old=load('r1_topology',sys.argv[1])
new=load('r2_topology',sys.argv[2])
base=Path('fixture.tsv').read_bytes().decode('ascii').splitlines(keepends=True)
summary=new.inspect('fixture.tsv')
assert summary.counts==(2042,5,3) and summary.minimum==.23 and summary.row[0]=='100'
print('synthetic positive fixture',summary)
def change(lines,idx,k,value):
    r=lines[idx].rstrip('\n').split('\t')
    r[k]=value
    lines[idx]='\t'.join(r)+'\n'
def verify(module,text):
    path=Path('trial.tsv')
    path.write_bytes(text.encode('ascii'))
    try:module.verify(path)
    except ValueError as exc:return str(exc)
    return 'ACCEPT'
def r1_mutation(lines):
    # R1 had neither the R2 header nor an END record.
    return verify(old,''.join(lines[:-1]).replace('F8A_LEAVES_R2','F8A_LEAVES_R1',1))
assert r1_mutation(base)=='ACCEPT'
idx=next(i for i,s in enumerate(base) if s.startswith('64\t'))
assert base[idx].split('\t')[3]=='0x1p-5'
controls={'overprecision','bad_N','truncated','lb_R1_threshold','fake_lb'}
count=0
def case(name,mutate,control=False,expected=None):
    global count
    lines=base.copy()
    mutate(lines)
    old_result='-'
    if control:
        old_result=r1_mutation(lines)
        assert (old_result=='ACCEPT')==(name in controls),(name,old_result)
    result=verify(new,''.join(lines))
    assert result!='ACCEPT',name
    if expected:assert expected in result,(name,result)
    print(name,'R1',old_result,'R2 REJECT',result)
    count+=1
case('duplicate',lambda s:s.insert(idx,s[idx]),True)
case('gap_1ulp',lambda s:change(s,idx,3,'0x1.0000000000001p-5'),True)
case('skip',lambda s:s.pop(idx),True)
case('nan',lambda s:change(s,idx,8,'nan'),True)
case('below',lambda s:change(s,idx,8,(.2250799).hex()),True)
case('incomplete',lambda s:s.__setitem__(0,s[0].replace('COMPLETE','INCOMPLETE')),True)
case('overprecision',lambda s:change(s,idx,3,'0x1.00000000000001p-5'),True,'noncanonical')
case('bad_N',lambda s:change(s,idx+6,9,'1'),True,'method/cutoff')
case('truncated',lambda s:s.__setitem__(-2,s[-2][:-3]),True)
case('lb_R1_threshold',lambda s:change(s,idx,8,new.TARGET.hex()),True,'bound incompatible')
case('fake_lb',lambda s:change(s,idx,8,(.6).hex()),True,'bound incompatible')
case('rounded_threshold',lambda s:change(s,idx,8,(.22508).hex()),expected='bound incompatible')
case('short_N_with_LF',lambda s:change(s,-2,9,'3'),expected='method/cutoff')
case('S1_nonzero',lambda s:change(s,idx,9,'128'))
case('S2_cutoff_from_S3',lambda s:change(s,idx+1,9,'352'))
case('S3_cutoff_from_S2',lambda s:change(s,idx+6,9,'384'))
case('wrong_method',lambda s:change(s,idx,7,'4'))
case('missing_sibling',lambda s:s.pop(2))
case('ancestor',lambda s:(change(s,2,1,'1'),change(s,2,2,'0'),s.insert(3,base[2])))
case('wrong_depth',lambda s:change(s,idx,2,'1'))
case('wrong_path',lambda s:change(s,idx,1,'-1'))
case('overlap',lambda s:change(s,2,3,'0x0p+0'))
case('extra_field',lambda s:change(s,idx,9,'0\t0'))
case('empty_line',lambda s:s.insert(2,'\n'))
case('leading_zero',lambda s:change(s,2,0,'00'))
case('old_header',lambda s:s.__setitem__(0,s[0].replace('R2','R1')))
case('no_footer',lambda s:s.pop())
case('truncated_file_at_cutoff',lambda s:(s.pop(),s.__setitem__(-1,s[-1][:-3])),expected='truncated')
case('partial_footer',lambda s:s.__setitem__(-1,s[-1][:-1]))
case('bad_total',lambda s:change(s,-1,1,'2049'))
case('bad_subtotal',lambda s:change(s,-1,3,'6'))
case('bad_min',lambda s:change(s,-1,5,(.24).hex()))
case('trailing',lambda s:s.append(' \n'))
print('all rejected',count)
# This plausible false claim cannot be distinguished without numerical evaluation.
lines=base.copy()
change(lines,idx,8,(.25).hex().replace('.0000000000000p','p'))
assert verify(new,''.join(lines))=='ACCEPT'
print('scope: plausible interior lb edit not detectable from topology and extrema alone')
