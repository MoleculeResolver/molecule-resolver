"""Run a small, live check of CTS-Lite's single and batch lookups.

Run from the repository root: python tests/live_cts_check.py
This sends public chemical identifiers to CTS-Lite and uses an in-memory cache.
"""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from moleculeresolver import MoleculeResolver


class LiveCTSResolver(MoleculeResolver):
    def get_java_path(self):
        return None


def main():
    cases = [
        ("name", ["citric acid", "caffeine"], ["311", "2519"]),
        ("cas", ["64-17-5", "58-08-2"], ["702", "2519"]),
        ("formula", ["CO"], ["281"]),
        ("cid", ["702", "2519"], ["702", "2519"]),
    ]
    failures = []
    with LiveCTSResolver(molecule_cache_db_path=":memory:") as resolver:
        for mode, identifiers, expected_cids in cases:
            try:
                results = resolver.get_molecules_from_CTS_batchmode(identifiers, mode)
                if "CTS_is_down" in resolver._message_slugs_shown:
                    raise SystemExit("CTS-Lite could not be reached; live checks were not completed.")
                for identifier, expected_cid, matches in zip(
                    identifiers, expected_cids, results, strict=True
                ):
                    if not matches or len(matches) != 1:
                        raise AssertionError(f"{identifier!r}: expected exactly one hit, got {matches!r}")
                    if f"pubchem cid: {expected_cid}" not in matches[0].additional_information:
                        raise AssertionError(
                            f"{identifier!r}: expected CID {expected_cid}, got "
                            f"{matches[0].additional_information!r}"
                        )
                    print(f"PASS batch {mode}: {identifier!r} -> CID {expected_cid}")
            except Exception as exc:
                failures.append(f"batch {mode}: {exc}")
                print(f"FAIL {failures[-1]}")

        try:
            result = resolver.get_molecule_from_CTS("glucose", "name")
            if result is None or "pubchem cid: 5793" not in result.additional_information:
                raise AssertionError(f"expected CID 5793, got {result!r}")
            print("PASS single name: 'glucose' -> CID 5793")
        except Exception as exc:
            failures.append(f"single name: {exc}")
            print(f"FAIL {failures[-1]}")

    if failures:
        raise SystemExit(f"{len(failures)} live check(s) failed")
    print("All live CTS checks passed.")


if __name__ == "__main__":
    main()
