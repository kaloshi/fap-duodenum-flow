"""Colours and markers per acquisition run for any number of runs (the lists are repeated if there are more runs than entries)."""
COLOURS = ["#7F7F7F", "#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#D55E00", "#F0E442", "#332288", "#882255", "#44AA99", "#999933"]
MARKERS = ["X", "o", "s", "^", "D", "v", "P", "*", "<", ">", "h", "p"]


def colour(run):
    return COLOURS[(int(run) - 1) % len(COLOURS)]


def marker(run):
    return MARKERS[(int(run) - 1) % len(MARKERS)]
