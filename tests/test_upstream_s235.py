"""Stock-only diagnostic, not a bug assertion. N, mm, MPa.
Run directly; --reference-only requires no Kratos. No staging code imported.
"""
import argparse
import csv
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory

E, NU, FY = 210000.0, 0.3, 235.0
TARGET = 0.002
CONTROL = 0.0001
FRACTURE_ENERGY, TRIANGLE_SIZE = 1000., 1.
LAW = 'SmallStrainIsotropicPlasticityPlaneStressVonMisesVonMises'
STEPS = (1, 2, 4, 8, 16, 32, 64, 128, 256)
SENSITIVITIES = (
    ('fracture_energy', 1, 10000., TRIANGLE_SIZE),
    ('geometry_size', 1, FRACTURE_ENERGY, 10.),
)


def q(s):
    x, y, t = s
    return math.sqrt(x*x - x*y + y*y + 3*t*t)


def elastic(de):
    x, y, g = de
    c = E / (1 - NU*NU)
    return (c*(x+NU*y), c*(y+NU*x), E/(2*(1+NU))*g)


def reference_history(n):
    """Independent Python modal BE reference using bisection, not production Newton."""
    s = (0., 0., 0.)
    de = elastic((TARGET/n, 0., 0.))
    a, b = E/(3*(1-NU)), E/(1+NU)
    for _ in range(n):
        trial = tuple(x+y for x,y in zip(s,de))
        r = q(trial)/FY
        if r <= 1:
            s = trial
            yield s
            continue
        x,y,t = trial
        m,d = (x+y)/2, (x-y)/2
        lo,hi = (r-1)/b, (r-1)/a
        for _ in range(65):
            k = (lo+hi)/2
            if m*m/(1+a*k)**2 + 3*(d*d+t*t)/(1+b*k)**2 > FY*FY:
                lo = k
            else:
                hi = k
        k = (lo+hi)/2
        mm,dd,tt = m/(1+a*k), d/(1+b*k), t/(1+b*k)
        s = (mm+dd,mm-dd,tt)
        yield s


def reference(n):
    return list(reference_history(n))[-1]
    return s


def stock(n, gf=FRACTURE_ENERGY, size=TRIANGLE_SIZE):
    import KratosMultiphysics as KM
    import KratosMultiphysics.ConstitutiveLawsApplication  # register law
    model = KM.Model()
    mp = model.CreateModelPart('Point')
    info = mp.ProcessInfo
    info.SetValue(KM.DOMAIN_SIZE, 2)
    info.SetValue(KM.NL_ITERATION_NUMBER, 1)
    # The stock law has a special elastic-only branch at STEP=1, iteration=1.
    # Fresh material history is zero; start the first actual load at STEP=2.
    info.SetValue(KM.STEP, 2)
    nodes = [mp.CreateNewNode(i,*xyz) for i,xyz in enumerate(
        [(0.,0.,0.),(size,0.,0.),(0.,size,0.)],1)]
    geo = KM.Triangle2D3(*nodes)
    materials = {'properties':[{'model_part_name':'Point','properties_id':1,
        'Material':{'constitutive_law':{'name':LAW},'Variables':{
            'YOUNG_MODULUS':E,'POISSON_RATIO':NU,'YIELD_STRESS':FY,
            'HARDENING_CURVE':3,'FRACTURE_ENERGY':gf,'DENSITY':0.},'Tables':{}}}]}
    # Use registered law via the stock JSON material reader, not a guessed Python class.
    with TemporaryDirectory() as tmp:
        path = Path(tmp)/'Materials.json'
        path.write_text(json.dumps(materials),encoding='utf-8')
        settings = KM.Parameters(json.dumps({'Parameters':{'materials_filename':str(path)}}))
        KM.ReadMaterialsUtility(settings, model)
    props = mp.GetProperties()[1]
    law = props.GetValue(KM.CONSTITUTIVE_LAW).Clone()
    shape = KM.Vector(3)
    for i in range(3): shape[i] = 1/3
    law.InitializeMaterial(props,geo,shape)
    if law.Check(props,geo,info) != 0:
        raise RuntimeError('Stock material Check failed')
    p = KM.ConstitutiveLawParameters(geo,props,info)
    strain,stress,matrix = KM.Vector(3),KM.Vector(3),KM.Matrix(3,3)
    p.SetStrainVector(strain); p.SetStressVector(stress)
    p.SetConstitutiveMatrix(matrix); p.SetShapeFunctionsValues(shape)
    opts = KM.Flags()
    opts.Set(KM.ConstitutiveLaw.USE_ELEMENT_PROVIDED_STRAIN,True)
    opts.Set(KM.ConstitutiveLaw.COMPUTE_STRESS,True)
    opts.Set(KM.ConstitutiveLaw.COMPUTE_CONSTITUTIVE_TENSOR,False)
    p.SetOptions(opts)
    # Elastic control without committing; detects configuration/elastic-matrix errors.
    strain[0],strain[1],strain[2] = CONTROL,0.,0.
    law.CalculateMaterialResponseCauchy(p)
    control = tuple(float(stress[i]) for i in range(3))
    control_error = max(abs(x-y) for x,y in zip(control, elastic((CONTROL,0.,0.))))
    if not all(math.isfinite(v) for v in control) or control_error > 1e-6:
        raise RuntimeError('Elastic control failed; do not interpret plastic comparison')
    print(f'Check=0, elastic control PASS: stress={control}, q={q(control):.12g}, '
          f'max component error={control_error:.12g} MPa')
    result = []
    for i in range(1,n+1):
        info.SetValue(KM.STEP,i+1)
        strain[0],strain[1],strain[2] = TARGET*i/n,0.,0.
        law.InitializeMaterialResponseCauchy(p)
        law.CalculateMaterialResponseCauchy(p)
        s = tuple(float(stress[j]) for j in range(3))
        if not all(math.isfinite(v) for v in s): raise RuntimeError('Nonfinite stress')
        law.FinalizeMaterialResponseCauchy(p)
        result.append(s)
    return control, result


def comparison(stock_stress, ref_stress):
    delta = tuple(x-y for x,y in zip(stock_stress, ref_stress))
    return (*stock_stress, q(stock_stress), q(stock_stress)-FY,
            *ref_stress, q(ref_stress), q(ref_stress)-FY,
            *delta, max(abs(value) for value in delta))


def run_case(case, n, gf, size, ref_history):
    print(f'Running {case}: N={n}, FRACTURE_ENERGY={gf:g} N/mm, triangle leg={size:g} mm')
    control, history = stock(n, gf, size)
    control_ref = elastic((CONTROL,0.,0.))
    rows = [(case, 'elastic_control', n, 0, CONTROL, 0., 0., gf, size,
             *comparison(control, control_ref))]
    for i, (s, ref) in enumerate(zip(history, ref_history, strict=True), 1):
        rows.append((case, 'increment', n, i, TARGET*i/n, 0., 0., gf, size,
                     *comparison(s, ref)))
    s, ref = history[-1], ref_history[-1]
    print(f'Committed {n} increments: stock={s}, q={q(s):.12g}, '
          f'F={q(s)-FY:+.12g} MPa, BE={ref}, '
          f'max component difference={rows[-1][-1]:.12g} MPa')
    return rows


def write_stresses(path, rows):
    with path.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.writer(stream, lineterminator='\n')
        writer.writerow((
            'case', 'stage', 'increments', 'increment', 'strain_x', 'strain_y', 'gamma_xy',
            'fracture_energy_n_per_mm', 'triangle_leg_mm',
            'stock_x_mpa', 'stock_y_mpa', 'stock_xy_mpa', 'stock_q_mpa', 'stock_f_mpa',
            'be_x_mpa', 'be_y_mpa', 'be_xy_mpa', 'be_q_mpa', 'be_f_mpa',
            'delta_x_mpa', 'delta_y_mpa', 'delta_xy_mpa', 'delta_inf_mpa',
        ))
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reference-only',action='store_true')
    parser.add_argument('--csv', type=Path, help='write the stock and matched reference histories')
    args = parser.parse_args()
    if args.reference_only and args.csv is not None:
        parser.error('--csv requires a stock run')
    one = reference(1)
    assert max(abs(x-y) for x,y in zip(one,(269.24711778,105.39186073,0.))) < 1e-7
    print('Single-step literature reference (MPa):')
    for name,s in [('2023 Eq39 radial',(264.395657,79.318697,0.)),
                   ('2023 Eq41 alternative',(313.211970,128.135011,0.)),
                   ('Modal BE',one),('3D oracle (manuscript)',(269.24711778,105.39186073,0.))]:
        print(f'{name:26} {s[0]:12.6f} {s[1]:12.6f} q={q(s):12.6f}')
    if not args.reference_only:
        from importlib.metadata import version
        print('Kratos packages:',version('KratosMultiphysics'),version('KratosConstitutiveLawsApplication'))
    rows = []
    if args.reference_only:
        print('\n N     reference_x   reference_y    stock_x       stock_y       |error|_inf      q_stock')
        for n in STEPS:
            ref = reference(n)
            print(f'{n:3} {ref[0]:14.8f} {ref[1]:14.8f}')
    else:
        for n in STEPS:
            rows.extend(run_case('baseline', n, FRACTURE_ENERGY, TRIANGLE_SIZE,
                                 list(reference_history(n))))
        for case, n, gf, size in SENSITIVITIES:
            rows.extend(run_case(case, n, gf, size, [one]))
    fine = reference(4096)
    print('Fine BE reference N=4096:',fine,'(not exact continuum)')
    if args.csv is not None:
        n = 4096
        rows.append(('refined_reference', 'endpoint', n, n, TARGET, 0., 0., None, None,
                     *(None,)*5, *fine, q(fine), q(fine)-FY, *(None,)*4))
        write_stresses(args.csv, rows)
        print(f'Wrote {len(rows)} rows to {args.csv}')


if __name__ == '__main__':
    main()
