"""Flatten a TOML config into shell `KEY=value` assignments (SECTION_KEY, upper case)."""
import argparse
import shlex

import tomli as tomllib


def run(config: str, sections: list[str] | None = None) -> list[str]:
    with open(config, "rb") as fh:
        data = tomllib.load(fh)
    lines = []
    for section, items in data.items():
        if sections and section not in sections:
            continue
        for key, value in items.items():
            if isinstance(value, bool):
                value = str(value).lower()
            lines.append(f"{section.upper()}_{key.upper()}={shlex.quote(str(value))}")
    return lines


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--config", required=True)
    p.add_argument("--sections", nargs="*", help="only these sections (default: all)")
    print("\n".join(run(**vars(p.parse_args(argv)))))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
