"""The golden module `logging`: the level `init` and `init_with_level` take from the environment variable and from their default (D14,
ADR 007 row 21). Class A. Levels are Rust's numbers: 0 off, 1 error, 2 warn, 3 info, 4 debug, 5 trace."""
import itertools

import golden as G
from emit import logfilter as L

WORDS = ["trace", "debug", "info", "warn", "error", "off", "TRACE", "Debug", "iNFO", "0", "1", "2", "3", "4", "5", "05", "0000000000000000000005"]
REFUSED = ["6", "10", "15", "51", "falak=12", "-1", "-0", "1.0", "99999999999999999999999", "+3", "+", " ", "\t", " debug", "debug ", "de bug", "debugg",
           "deb", "warning", "none", "all", "fatal", "Falak", "fala", "falaks", "falak::orbit", "falak::orbit=debug", "falak::nbody=off,falak=debug",
           "falaks=debug", "other=debug", "debug,other=off", "falak =debug", "falak= debug", "falak=debug ", "falak==debug", "falak=debug=info", "falak=6",
           "falak=+", "falak=-1", "falak=verbose", "=debug", "=", "falak:debug", "falak[span]=debug", "[span]=debug", "falak{x}=debug", "debug;info",
           "debug info", "d\u00e9bug", "فلك=debug", "debug,verbose", "verbose,debug", "\x00", "falak=debug,falak::cr3bp=off"]
DEFAULTS = ["info", "debug", "trace", "warn", "off", "", ",", "verbose", "verbose,debug", "falak=debug", "falak=debug,trace", "info,falak", "6", "INFO", "4", "falak=9,warn",
            "falak=debug,falak=9", "warn,9", "9,warn,falak=off,falak=x"]


def emit():
    L.self_checks()
    m = G.Module("logging")
    items = WORDS + ["falak", "falak="] + ["falak=" + w for w in WORDS] + ["falak=+3", "falak=+5"]
    few = ["", "debug", "error", "off", "falak", "falak=warn", "falak=OFF", "falak=+3"]
    values = ["", ",", ",,"] + items + [a + "," + b for a, b in itertools.product(few, few)] + [f"info,{a},{b}," for a, b in itertools.product(few, few)]
    for text in dict.fromkeys(values):
        if L.level(text) is None:
            raise ValueError(f"{text!r} should be read")
    for text in REFUSED:
        if L.level(text) is not None:
            raise ValueError(f"{text!r} should be refused")
    m.row("logging::init", "A", [G.NONE], [G.i(3)], "unset")
    for text in dict.fromkeys(values + REFUSED):
        lv = L.level(text)
        m.row("logging::init", "A", [G.s(text)], [G.i(3 if lv is None else lv)], "refused: the default" if lv is None else "")
    for default in dict.fromkeys(DEFAULTS + values + REFUSED):
        m.row("logging::init_with_level", "A", [G.s(default), G.NONE], [G.i(L.lenient(default))], "unset")
    for default, text in itertools.product(DEFAULTS, ["", "debug", "falak=warn", "other=debug", "6"]):
        lv = L.level(text)
        m.row("logging::init_with_level", "A", [G.s(default), G.s(text)], [G.i(L.lenient(default) if lv is None else lv)], "refused" if lv is None else "")
    return m
