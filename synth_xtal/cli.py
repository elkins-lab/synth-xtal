import argparse
import logging
import sys

from . import __version__
from .observations import simulate_observations
from .simulator import calculate_structure_factors, simulate_diffraction


def main():
    parser = argparse.ArgumentParser(
        prog="synth-xtal",
        description="Simulate X-ray crystallography diffraction data from atomic models.",
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    parser.add_argument("input", type=str, help="Input PDB or mmCIF file.")
    parser.add_argument("-o", "--output", type=str, required=True, help="Output MTZ file path.")
    parser.add_argument(
        "-d",
        "--resolution",
        type=float,
        default=2.0,
        help="High resolution limit in Ångströms (default: 2.0).",
    )
    parser.add_argument(
        "--margin",
        type=float,
        default=10.0,
        help="Margin in Ångströms for the unit cell bounding box if PDB lacks cell (default: 10.0).",
    )
    parser.add_argument(
        "--bulk-solvent",
        action="store_true",
        help="Enable flat bulk solvent modeling.",
    )
    parser.add_argument(
        "--k-sol",
        type=float,
        default=0.35,
        help="Bulk solvent scale factor (default: 0.35).",
    )
    parser.add_argument(
        "--b-sol",
        type=float,
        default=45.0,
        help="Bulk solvent B-factor (default: 45.0).",
    )
    parser.add_argument(
        "--ignore-anisou",
        action="store_true",
        help="Ignore all ANISOU records and use isotropic B-factors.",
    )

    group = parser.add_argument_group(
        "anomalous scattering", "Add columns with separate values for Friedel mates."
    )
    group.add_argument(
        "--wavelength",
        type=float,
        help="X-ray wavelength in Ångströms, used to calculate f' and f'' of every element.",
    )
    group.add_argument(
        "--anomalous-factors",
        nargs=3,
        action="append",
        metavar=("ELEMENT", "F_PRIME", "F_DOUBLE_PRIME"),
        help="Set f' and f'' of an element, for example: Se -8.0 4.5. Can be repeated.",
    )

    group = parser.add_argument_group(
        "simulated observations", "Add noisy intensities and amplitudes, and R-free flags."
    )
    group.add_argument(
        "--observations",
        action="store_true",
        help="Add columns with simulated experimental data. Needed for the options below.",
    )
    group.add_argument(
        "--i-over-sigma",
        type=float,
        help="Mean I/sigma(I) in the outer resolution shell (default: 2.0).",
    )
    group.add_argument(
        "--completeness",
        type=float,
        help="Fraction of the reflections that are measured (default: 1.0).",
    )
    group.add_argument(
        "--free-fraction",
        type=float,
        help="Fraction of the reflections in the R-free test set (default: 0.05).",
    )
    group.add_argument(
        "--systematic-error",
        type=float,
        help="Error proportional to the intensity (default: 0.03). Lower it for weak anomalous "
        "signals.",
    )
    group.add_argument(
        "--seed",
        type=int,
        help="Seed for the random numbers, to get the same result every time.",
    )

    args = parser.parse_args()

    names = ("i_over_sigma", "completeness", "free_fraction", "systematic_error", "seed")
    observation_options = {n: getattr(args, n) for n in names if getattr(args, n) is not None}
    if observation_options and not args.observations:
        option = "--" + next(iter(observation_options)).replace("_", "-")
        parser.error(f"{option} needs --observations")

    anomalous_factors = None
    if args.anomalous_factors:
        try:
            anomalous_factors = {e: (float(a), float(b)) for e, a, b in args.anomalous_factors}
        except ValueError:
            parser.error(
                "--anomalous-factors needs an element and two numbers, such as Se -8.0 4.5"
            )

    # The library only logs its progress. Show it to command-line users.
    logging.basicConfig(format="%(message)s", stream=sys.stdout)
    logging.getLogger("synth_xtal").setLevel(logging.INFO)

    try:
        options = {
            "d_min": args.resolution,
            "margin": args.margin,
            "use_bulk_solvent": args.bulk_solvent,
            "k_sol": args.k_sol,
            "b_sol": args.b_sol,
            "ignore_anisou": args.ignore_anisou,
            "wavelength": args.wavelength,
            "anomalous_factors": anomalous_factors,
        }
        if args.observations:
            ds = calculate_structure_factors(args.input, **options)
            ds = simulate_observations(ds, **observation_options)
            ds.write_mtz(args.output)
            print(f"Simulated observations written to {args.output}")
        else:
            simulate_diffraction(input_pdb=args.input, output_mtz=args.output, **options)
    except Exception as e:
        print(f"Error: {e}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
