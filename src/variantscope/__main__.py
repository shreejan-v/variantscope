"""Allow ``python -m variantscope`` as well as the installed console script."""

from variantscope.cli import main

if __name__ == "__main__":
    raise SystemExit(main())
