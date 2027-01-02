#!/usr/bin/env python3
"""Replay the local scripts in a clean temporary tree. Use --wave2 for the sibling checks."""
import argparse
import copy
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT=Path(__file__).resolve().parent


def file_id(p):
    return int(p.stem.split('_')[1])


def anchors(x):
    trace=x[1]['Z_trace']
    assert trace==[24*j for j in (2,-7,21,0)]
    lin=x[1]['mixed_norm_sum_equals_8_times']
    assert lin==[7,2,0,1] and sum(a*b for a,b in zip(lin,trace))==0
    seed=x[46]['data']
    model=next(a for a in x[45]['ranks'] if a['rank']==seed['total_rank'])
    assert model['power']==32*seed['total_rank']==9280000
    assert seed['rank_mod_1009']==36 and seed['step']==[22,70]
    assert model['score_lower_1e14']>99897973399000
    integral=x[24]['integrated_character']
    cls=x[101]['input']
    assert x[24]['graph_dimension']==6 and integral['ch2_Z']==cls['central_Z']
    assert integral['rank_with_lines']==cls['central_rank']
    assert integral['opposite_pairs']*2*integral['norm_of_line_slope']**2==integral['missing_square_coefficient']
    common=x[102]['base']; ring=x[110]['ring']
    assert x[98]['low_monomials']==common['shared_coefficients']==ring['total']-ring['degree_seven']
    assert common['degree_seven_kernel']==[ring['omitted']] and ring['total']==ring['projected']+1
    tower=x[111]['base']
    assert tower['first_hidden']==ring['omitted']
    assert tower['shared_coefficients']==tower['hidden_coefficients_through_order_13']==common['shared_coefficients']
    assert x[111]['projector']['relative_K0_weights']==x[101]['relative']['ambiguity_weights']
    assert x[109]['polynomial']['rank']==8
    assert x[112]['ambient']['dims']==[1,21,63,35]
    assert x[112]['ambient']['threshold']*2==trace[0]
    assert x[113]['polynomial_model']['main']['nullities']==[0,0,0]
    assert min(x[114]['rank_examples'],key=lambda a:a['positive_degree'])['positive_degree']>0
    assert x[115]['cases'][-1]['source_rank']==x[109]['polynomial']['rank']
    assert all(row['rank_17']==[17,0,0,1] for row in x[116]['ambient'])
    assert x[117]['chi']==x[116]['ambient'][0]['rank_17']
    assert x[117]['wrong_twist_controls']==x[117]['checked']*3
    assert [r['ranks'] for r in x[118]['flag_tests']]==[[1]*5,[4,1],[5]]
    assert x[118]['flag_tests'][-1]['ranks'][0]==x[104]['rank_seven_minimum_regular_neighbors']
    assert x[119]['moments']['variables']==x[119]['moments']['rank']+1
    assert x[119]['assignments']['rank']+x[119]['assignments']['nullity']==64
    pack=x[120]['packing']
    assert pack['regular_slope_lower_bound']==138==2*(1+pack['rank_one_neighbors'])+pack['rank_two_neighbors']+pack['extra']
    assert x[120]['minors']['independent']==70
    assert x[121]['polynomial']['primitive_term']==x[109]['polynomial']['primitive_term']
    assert set(a['rank'] for a in x[121]['expanded'] if a['d']==4)=={x[122]['fixed_class']['rank']}=={5}
    assert all(a['rank']==x[117]['central_rank'] for a in x[121]['symbolic'])
    assert x[123]['restriction']['trace_pair']==-16
    assert x[125]['pattern']['signed_ranks']==x[124]['sharp']['signed_ranks']
    assert x[125]['pattern']['unique']==x[124]['sharp']['tails']
    assert x[126]['examples'][0]['upper']==x[127]['separation']['example']['N']
    assert x[127]['block']['low_rank']==x[128]['product']['cohomology_rank']==5
    assert x[128]['product']['residual_exponent']==[ring['omitted'].count(i) for i in range(7)]
    assert x[129]['examples'][1]['first_sufficient']==x[130]['polar']['rank_five']
    assert x[130]['cuts']['lists']==x[130]['cuts']['inside']+x[130]['cuts']['at_break']
    assert x[131]['single_possible_rank_after_dual']==x[131]['sample'][2]['after_dual']==2
    assert x[132]['sample_sections'][0]-x[132]['sample_sections'][1]==1
    for a in x[121]['expanded']:
        if a['d']!=4:continue
        z=next(b for b in x[132]['expanded'] if b['s']==a['s'])
        assert (-a['bottom'],a['top'])==(z['last_source'],z['positive'])
        assert z['forced_m_over_a']==-a['bottom']-a['top']
    assert x[133]['flags']['rank_per_center']==x[134]['classes']['output_rank']==5
    assert x[133]['flags']['total_auxiliary_rank']==2*x[134]['classes']['output_rank']
    assert x[134]['classes']['normalizing_multiple']==x[131]['single_possible_rank_after_dual']
    assert sum(x[134]['even']['ranks_0_2_4'])==3**6
    assert x[135]['local_form']['wrong_contractions']+x[135]['local_form']['on_surface']==x[135]['local_form']['points']
    assert sum(x[136]['coordinate_losses'].values())==sum(x[112]['ambient']['dims'])
    assert x[136]['periods']==len(x[128]['product']['residual_exponent'])
    assert x[137]['lower']['minimum']==x[138]['cuts']['lower']
    assert x[137]['lower']['primitive_norm']==x[141]['formula']['primitive_square']=='48/325'
    assert x[137]['lattice']['minor_gcd']==x[137]['lattice']['denominator']**2
    assert x[138]['cuts']['tests'][1]['zero_degree']=='297/800'
    assert x[139]['fibers']['counts'][-1]['difference']==-1
    assert x[139]['fibers']['least_t_in_triple_test']==x[138]['cuts']['tests'][1]['t']
    assert x[140]['big'][0]=='225/16' and x[140]['exceptional']['wrong_sign_missed']>0
    assert x[141]['descent']['primitive_mod_nine']==0 and x[141]['descent']['solutions_mod_nine']==27
    assert x[142]['pair_bound']+x[143]['ranks']['bundle_rank']==x[142]['corrected_rank']==40
    assert x[143]['ranks']['Evaluation_columns']==x[109]['polynomial']['rank']
    assert x[143]['ranks']['bundle_rank']==x[122]['fixed_class']['rank']
    assert x[144]['small']['staircases']==1715
    for row in x[144]['complete_intersections']:
        assert 2*(row['genus']-1)==(row['degree']+row['d']-4)*row['n']
    assert x[145]['incidence'][2]['number']==x[145]['incidence'][2]['parameter_dimension']+1
    assert x[146]['slices']['slice_factor']==x[143]['ranks']['bundle_rank']
    for a in x[121]['expanded']:
        if a['d']==4:
            z=next(r for r in x[147]['interleaved'] if r['s']==a['s'])
            assert z['target']==a['target'] and z['u']==1-a['bottom']
            assert z['fixed_divisor']+z['p']==z['u']
    assert x[148]['weight_two_first_chain_degree']==x[148]['cases'][1]['homology'].index(1)
    assert x[149]['obstructions']['independent']==sum(x[149]['obstructions'][s] for s in ('h1','h2','h3'))
    assert x[149]['obstructions']['h2']==sum(x[112]['ambient']['dims'])
    assert x[150]['scaling']['expanded_copies']==2**x[148]['weight_two_first_chain_degree']-1
    assert x[151]['directional']==45*(4+8+x[149]['obstructions']['h1'])
    assert x[152]['diagonal']['through_three']==len(x[151]['multiplicities'])
    assert x[152]['diagonal']['only_two']+x[152]['diagonal']['through_three']==x[152]['diagonal']['tests']
    for z in x[153]['examples']:
        assert z['u']==next(v['u'] for v in x[147]['interleaved'] if z['s']==v['s'])
        a,b,c=z['forced_curve_degrees']
        assert a==b+1 and c==a+b+2
    assert all(z['weak']==2*z['q']+2 and z['quadratic']==(z['q']+1)*(z['q']+2)
               for z in x[154]['lengths'])
    assert x[155]['ranks'][-1]['alternating']==x[149]['obstructions']['h1']
    assert max(z['pairs'] for z in x[156]['interpolation'])==x[142]['pair_bound']
    assert x[156]['interpolation'][-1]['pairs']==x[142]['pair_bound']
    for a,b,c in zip(x[155]['degrees'],x[156]['restriction'],x[157]['deformations']):
        assert a['span']==b['span']==c[0]
        assert a['deformation'][-1]==c[3]==5-b['cone']
    from fractions import Fraction
    for p in x[158]['patterns'][1:]:
        U=p['U']
        assert p['exceptional']==8*U**2
        assert abs(Fraction(p['fourth_scaled'])+Fraction(1,4))<Fraction(30,U)
        assert Fraction(p['jj'])>Fraction(p['upper'])
    for v in x[159]['projection']:
        assert 15*v['two_direction_fourth']==2*v['third']
    assert x[159]['link']['cases']==x[159]['link']['canonical_shift_faults']+32
    for v in x[160]['growth']:
        assert abs(Fraction(v['scaled'])-1)<Fraction(500,v['U'])
        assert abs(Fraction(v['without_fourth']))<Fraction(500,v['U'])
    assert x[160]['leading_denominator']==24*x[160]['leading_numerator']
    assert x[161]['flag']['strata'][-1]==[2,3,3]
    assert x[161]['extrema']['completed_square']==[x[149]['obstructions']['h1'],-7,3]
    assert x[162]['nonreduced']['tests']==30*29
    assert [r['dim'] for r in x[162]['shifts']]==[3]*3+[4]*3
    assert x[163]['local']['lengths']==[1,2,6]
    assert x[163]['directions']['minimum']==16-240//2
    assert x[164]['gaps']['wrong_sign_hits']==x[164]['gaps']['all_inside']
    assert x[164]['modules']['vertical_length']==x[163]['local']['lengths'][0]
    assert x[165]['recurrences']['middle_faults']==x[165]['recurrences']['overlap']
    assert all(2*z['last_possible_a']<z['N']<=2*z['last_possible_a']+2 for z in x[165]['samples'])
    assert x[166]['residues']['pairs']==20**2-4**2
    assert {p for z in x[166]['rays'] if (z['p'],z['q'])==(2,3) for p in z['over14']}=={41,61}
    assert x[167]['peak']['rank_limit']==x[117]['central_rank']
    assert x[167]['checked_vertices']==sum(z.get('vertices',0) for z in x[167]['certificates'])
    assert x[167]['missing_cases_rejected']==x[167]['faulty_weights_rejected']==13
    assert x[168]['lines']['signature']==[1,5] and x[168]['witness']['plane_minimum']==36
    assert Fraction(x[168]['average']['universal_bound'])==Fraction(36,1820)
    assert x[169]['divisors']['positive_dimension']==x[170]['halves']['rank']
    assert x[169]['divisors']['anticommuting_pairs']==210
    assert x[170]['restriction']['end_cone_min']==x[171]['vanishing']['restriction_min']==2
    assert x[171]['interpolation']['pushes']==2*x[149]['obstructions']['h1']+1
    assert x[172]['bounds']['slope_bounds']==['1/4','1/3']
    assert x[173]['numbers']['forced_one']+x[173]['numbers']['empty']==x[173]['numbers']['checked']//5
    assert x[173]['terms']['support_comparison_through']==x[170]['restriction']['support_min']
    assert x[174]['matrix']['partial_transpose_rank']==2*x[170]['halves']['rank']
    assert x[175]['pairing']['planes']==56 and x[175]['ranks']['minimum_rank']==4
    assert Fraction(x[175]['pairing']['kappa_lower'])*11==12*Fraction(x[175]['pairing']['rho_lower'])
    assert x[176]['support']['smallest_jump']==x[175]['ranks']['minimum_rank']
    assert x[176]['exterior'][-1]['top']==40320
    assert x[177]['gap']['minimum_distance']*2==max(x[176]['support']['boundary'])
    assert x[178]['filtration']['widths'][-2:]==[[6,34,7,0],[7,43,8,1]]
    assert x[178]['laplacian']['dimensions'][8]==12870
    assert x[179]['rays']['minimizers']==sum(2**i for i in range(1,7))
    assert x[180]['maps']['adjacent_faults']==19
    assert all(b==2**n-1 and c==1 for n,a,b,c in x[180]['profiles'])
    assert x[181]['order'][3][1]==common['shared_coefficients']
    assert x[181]['counts']['degree_spans'][-1]==x[178]['filtration']['widths'][-2][2]
    assert x[182]['curves']['tests']==x[182]['curves']['wrong_rr_sign']
    assert x[182]['determinant']['boundary_cohomology']==[1,2,1]
    assert x[183]['reduction']['tests']==5*3**5
    assert x[183]['top']['lower_power_faults']==3**4
    assert x[184]['points']['examples']==4420 and x[184]['points']['missing_point']==1617
    assert x[184]['curves']['examples']==x[184]['curves']['reversed_cube_faults']
    assert x[185]['truncation']['min_low']==x[186]['split']['min_cut_degree']==3
    assert x[185]['support']['allowed'][0]==[14,15,-1]
    assert x[185]['sign']['at_boundary']==[56,0,16,8]
    assert x[186]['restriction']['multiplier']==5**12
    assert x[187]['weights']['ambiguity']==[x[111]['projector'][key] for key in ('relative_K1_weights','relative_K0_weights')]
    assert x[187]['weights']['Uden']==9176764907520
    assert x[188]['generic']['point_and_normal'][2][1]==x[111]['base']['full_coefficients']
    assert x[189]['arcs'][-1][1:]==[common['shared_coefficients']]*2
    graph=x[103];pole=x[104]
    assert graph['counts'][-1]==[pole['vertices'],pole['edges'],1]
    assert sum(n for v,e,n in graph['counts'])==graph['edge_components']
    assert sum(n*e for v,e,n in graph['counts'])==graph['edges']
    assert all(a<pole['rank_seven_minimum_regular_neighbors'] for a in pole['regular_cap_by_pole_type'].values())
    branch=x[108]
    assert branch['transverse_nullity']==branch['gauge_rank']<branch['without_cross_equations_nullity']
    return dict(score_lower_1e14=model['score_lower_1e14'],power=model['power'],
                trace=trace,common_jet_coefficients=common['shared_coefficients'],
                edge_components=graph['edge_components'])


def controls(x):
    faults=[(1,('Z_trace',1)),(46,('data','rank_mod_1009')),(101,('input','central_Z')),
            (110,('ring','projected')),(104,('vertices',)),(108,('gauge_rank',)),
            (111,('base','hidden_coefficients_through_order_13')),
            (112,('ambient','threshold')),(115,('cases',1,'source_rank')),(116,('ambient',0,'rank_17',2)),
            (117,('chi',0)),(118,('flag_tests',1,'ranks',0)),
            (119,('moments','rank')),(120,('packing','extra')),
            (121,('polynomial','primitive_term')),(122,('fixed_class','rank')),
            (123,('restriction','trace_pair')),(124,('sharp','tails',0)),(125,('pattern','signed_ranks',1)),
            (126,('examples',0,'upper')),(127,('block','low_rank')),(128,('product','residual_exponent',0)),
            (129,('examples',1,'first_sufficient')),(130,('cuts','inside')),
            (131,('sample',2,'after_dual')),(132,('expanded',4,'last_source')),
            (133,('flags','rank_per_center')),(134,('even','ranks_0_2_4',0)),
            (135,('local_form','on_surface')),(136,('coordinate_losses','6')),
            (137,('lattice','minor_gcd')),(138,('cuts','tests',1,'t')),
            (139,('fibers','counts',2,'difference')),(140,('big',0)),
            (141,('descent','primitive_mod_nine')),(142,('pair_bound',)),(143,('ranks','bundle_rank')),
            (144,('small','staircases')),(145,('incidence',2,'number')),
            (146,('slices','slice_factor')),(147,('interleaved',0,'fixed_divisor')),
            (148,('weight_two_first_chain_degree',)),(149,('obstructions','h2')),
            (150,('scaling','expanded_copies')),(151,('directional',)),(152,('diagonal','only_two')),
            (153,('examples',0,'forced_curve_degrees',0)),(154,('lengths',2,'weak')),
            (155,('ranks',-1,'alternating')),(156,('interpolation',-1,'pairs')),
            (157,('deformations',2,3)),(158,('patterns',-1,'exceptional')),
            (159,('projection',1,'third')),(160,('leading_denominator',)),
            (161,('flag','strata',-1,1)),
            (162,('nonreduced','tests')),(163,('directions','minimum')),
            (164,('gaps','wrong_sign_hits')),(165,('recurrences','overlap')),
            (166,('residues','pairs')),(167,('checked_vertices',)),
            (168,('witness','plane_minimum')),(169,('divisors','anticommuting_pairs')),
            (170,('halves','rank')),(171,('interpolation','pushes')),
            (172,('bounds','slope_bounds',1)),(173,('numbers','empty')),
            (174,('matrix','partial_transpose_rank')),(175,('pairing','planes')),
            (176,('exterior',-1,'top')),(177,('gap','minimum_distance')),
            (178,('filtration','widths',-1,3)),(179,('rays','minimizers')),
            (180,('maps','adjacent_faults')),(181,('order',3,1)),
            (182,('curves','wrong_rr_sign')),(183,('reduction','tests')),
            (184,('points','missing_point')),(185,('sign','at_boundary',1)),
            (186,('restriction','multiplier')),(187,('weights','Uden')),
            (188,('generic','point_and_normal',2,1)),(189,('arcs',-1,2))]
    for k,keys in faults:
        a=x.copy()
        node=a[k]=copy.deepcopy(x[k])
        for j in keys[:-1]:node=node[j]
        node[keys[-1]]+=('1' if isinstance(node[keys[-1]],str) else 1)
        try:anchors(a)
        except AssertionError:continue
        raise AssertionError((k,keys))
    return [k for k,_ in faults]


def wave2():
    root=ROOT.parent/'w2_t1_astra_residual_spin27_q1_b4_and_x4_gysin'
    spec=importlib.util.spec_from_file_location('w2replay',root/'verify_99_replay.py')
    m=importlib.util.module_from_spec(spec)
    sys.dont_write_bytecode=True
    spec.loader.exec_module(m)
    d={k:json.loads((root/'receipts'/(m.FILES[k-1]+'.json')).read_text()) for k in (25,26,*range(33,39))}
    tests=[m.unequal,lambda x:m.stable_quiver(x,d[26],d[25]),m.projection,
           lambda x:m.grade_patterns(x,d[25],d[26]),m.cycle_check,lambda x:m.orbit_check(x,d[37])]
    for k,fn in enumerate(tests,33):fn(d[k])
    print('Wave 2 receipts 33 to 38 verified read-only',flush=True)


def replay():
    files=sorted([p for p in ROOT.glob('verify_[0-9]*.py') if p.name!=Path(__file__).name],key=file_id)
    assert len({file_id(p) for p in files})==len(files)
    assert set(range(1,190))-{99}<={file_id(p) for p in files}
    data={};failed=[]
    env={**os.environ,'PYTHONDONTWRITEBYTECODE':'1','PYTHONHASHSEED':'0',
         'VECLIB_MAXIMUM_THREADS':'1','OPENBLAS_NUM_THREADS':'1'}
    env.pop('PYTHONOPTIMIZE',None)
    env.pop('PYTHONPATH',None)
    with tempfile.TemporaryDirectory(prefix='wave3-replay-') as d:
        tmp=Path(d)
        (tmp/'receipts').mkdir()
        for p in files:
            cp=Path(shutil.copy(p,tmp))
            fn=p.stem[7:]+'.json'
            proc=subprocess.run([sys.executable,'-B',cp.name],cwd=tmp,capture_output=True,text=True,env=env)
            r=tmp/'receipts'/fn
            if proc.returncode or not r.is_file():
                failed.append(p.name)
                print(p.name,'FAIL',proc.stdout[-500:],proc.stderr[-1200:],flush=True)
                continue
            val=json.loads(r.read_text())
            ref=ROOT/'receipts'/fn
            if ref.is_file() and json.loads(ref.read_text())!=val:
                failed.append(p.name)
                print(p.name,'receipt mismatch',flush=True)
                continue
            data[file_id(p)]=val
            print(p.name,'passed',flush=True)
    if failed:raise AssertionError(failed)
    out=dict(script_count=len(files),checks=[p.stem[7:] for p in files],anchors=anchors(data),
             rejected_mutations=controls(data))
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/99_replay.json').write_text(json.dumps(out,indent=2)+'\n')
    print('Passed',len(files),'scripts and',len(out['rejected_mutations']),'independent replay controls')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without optimization for the assertion tests')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--wave2',action='store_true',help='also verify the Wave 2 inputs in the sibling directory')
    args=parser.parse_args()
    if args.wave2:wave2()
    replay()
