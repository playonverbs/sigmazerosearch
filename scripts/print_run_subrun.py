import sys

import uproot as up


def main(ntuple: str):
    tree = up.open(ntuple + ":ana/OutputTree")

    print(tree.num_entries)

    array = tree.arrays()

    array.show()

    for elem in array:
        print(f"{elem.run} {elem.subrun}")


if __name__ == "__main__":
    main(sys.argv[1])
