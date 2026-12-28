import click
import uproot as up
from tabulate import tabulate


@click.command()
@click.argument("input", type=click.Path(exists=True), nargs=-1)
@click.option(
    "--doc-table",
    "-dt",
    is_flag=True,
    help="Output in markdown format, suitable for docs",
)
def main(input, doc_table: bool):
    for rest in input:
        fd = up.open(rest)
        nt = fd.get("ana/OutputTree")

        if doc_table:
            print(
                tabulate(
                    {
                        "Variable": nt.typenames().keys(),
                        "Type": nt.typenames().values(),
                        "Notes": [],
                        "Bounds": [],
                        "Units": [],
                    },
                    headers="keys",
                    tablefmt="github",
                )
            )
        else:
            print(
                tabulate(
                    nt.typenames().items(),
                    headers=["Branch", "Type"],
                    tablefmt="rounded_outline",
                )
            )


if __name__ == "__main__":
    main()
