"""Print short strain-controlled histories using the actual C++ laws."""
import argparse
from tests.common import LAW_NAMES, MaterialPoint
from tests.reference import von_mises


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--law', choices=(*LAW_NAMES, 'all'), default='all')
    parser.add_argument('--hardening', type=float, default=0.)
    args = parser.parse_args()
    for name in LAW_NAMES if args.law == 'all' else (args.law,):
        point = MaterialPoint(name, args.hardening if name == 'j2' else 0.)
        history = ((-.0001, -.0001, 0.), (-.0001, .0005, 0.),
                   (.0001, .0001, 0.), (0., 0., .0001)) if name == 'no-tension' else (
                   (.0001, 0., 0.), (.002, 0., 0.), (.0018, 0., 0.), (.002, 0., 0.))
        print(f'\n{name}: exx, eyy, gamma_xy, sxx, syy, txy, von_mises [MPa]')
        for strain in history:
            stress, _ = point.evaluate(strain, commit=True)
            print(', '.join(f'{v:.9g}' for v in (*strain, *stress, von_mises(stress))))


if __name__ == '__main__':
    main()
