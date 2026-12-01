"""Run simulated experiments, cluster real data, or validate real-data clusters."""

import argparse

from benchmarks import benchmark, biological_validation, real_clustering


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="experiment", required=True)

    synthetic = commands.add_parser("synthetic", help="Score clustering on simulated data.")
    benchmark.add_arguments(synthetic)
    synthetic.add_argument("--plots", action="store_true", help="Plot a complete sweep (requires Pillow).")

    real = commands.add_parser("real", help="Cluster the cleaned GSE3635 expression matrix.")
    real_clustering.add_arguments(real)

    biological = commands.add_parser("biological", help="Validate saved GSE3635 clusters.")
    biological_validation.add_arguments(biological)
    args = parser.parse_args()

    try:
        if args.experiment == "real":
            real_clustering.run(args)
            return
        if args.experiment == "biological":
            biological_validation.run(args)
            return

        if args.plots:
            if "sweep" not in args.groups:
                parser.error("--plots requires the sweep group")
            from plotting import summarize_results
        benchmark.run(args)
        if args.plots:
            summarize_results.main([
                "--results", str(args.output / "results.csv"),
                "--output", str(args.output / "summary"),
            ])
    except (ValueError, OSError, ImportError) as error:
        parser.exit(1, f"Error: {error}\n")


if __name__ == "__main__":
    main()
