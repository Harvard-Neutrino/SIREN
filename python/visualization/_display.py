"""What the viewer shows: every show/hide, color and surface choice in one place.

A choice belongs to a material (by its label), a layer (by its label) or a
volume (by a volume rule's label, or ``volume_key(logical name)`` for one
logical volume chosen in the window). Each may set a color, a surface
("solid" or "see-through") and whether it is shown; ``None`` leaves the
decision to the next level. A volume's choice beats its layer's, which beats
its material's; the window-wide ``surface`` applies where none chooses.
"""
from dataclasses import dataclass, replace

KINDS = ("material", "layer", "volume")


def volume_key(logical_name):
    """The key of one logical volume chosen in the window (all its copies)."""
    return "lv:" + logical_name


@dataclass
class Choice:
    color: tuple = None
    opacity: str = None    # "solid", "see-through" or None (the file's key name)
    shown: bool = True


class Display:
    def __init__(self, presets, gas_visible=False):
        self.color_mode = presets["color_mode"]    # "custom" or "density"
        self.surface = presets["surfaces"]         # where no choice sets one
        self.solid_alpha = presets["opacity"]
        self.see_through_alpha = presets["see_through"]
        self.alpha_override = None                 # the n and m keys
        self.gas_visible = gas_visible
        self._choices = {}
        for kind in KINDS:
            for row in presets[kind + "s"]:
                self._choices[kind, row["label"]] = Choice(row["color"], row["opacity"], row["shown"])

    def choice(self, kind, key):
        """The choice for one item; an unset item reads as Choice()."""
        return self._choices.get((kind, key)) or Choice()

    def choose(self, kind, key, **change):
        self._choices[kind, key] = replace(self.choice(kind, key), **change)

    def choices(self, kind):
        """(key, Choice) of every item of one kind with a choice of its own."""
        return [(key, value) for (k, key), value in self._choices.items() if k == kind]

    def shown(self, kind, key):
        return self.choice(kind, key).shown

    def all_shown(self, material, layer=None, volume=None):
        """Whether a placed volume is shown by its material, its layer and its volume."""
        return bool((layer is None or self.shown("layer", layer)) and
                    (volume is None or self.shown("volume", volume)) and
                    self.shown("material", material))

    def color_source(self, material, layer=None, volume=None):
        """(kind, key) of the most specific choice that sets a color, or None."""
        for kind, key in (("volume", volume), ("layer", layer), ("material", material)):
            if key is not None and self.choice(kind, key).color is not None:
                return kind, key
        return None

    def toggle_shown(self, kind, key):
        self.choose(kind, key, shown=not self.shown(kind, key))

    def anything_hidden(self):
        return any(not c.shown for c in self._choices.values())

    def show_all(self):
        for key, value in list(self._choices.items()):
            self._choices[key] = replace(value, shown=True)

    def resolve(self, material, layer=None, volume=None):
        """(custom color or None, surface) of a placed volume, most specific choice first."""
        chain = [self._choices.get(("volume", volume)) if volume else None,
                 self._choices.get(("layer", layer)), self._choices.get(("material", material))]
        chain = [c for c in chain if c is not None]
        color = next((c.color for c in chain if c.color is not None), None)
        surface = next((c.opacity for c in chain if c.opacity), self.surface)
        return (color if self.color_mode == "custom" else None), surface

    def alpha(self, surface):
        if self.alpha_override is not None:
            return self.alpha_override
        return self.solid_alpha if surface == "solid" else self.see_through_alpha

    def step_alpha(self, step):
        """n and m: every surface more or less transparent; at 1 the choices return."""
        alpha = min(1., max(.05, (1. if self.alpha_override is None else self.alpha_override) + step))
        self.alpha_override = None if alpha >= 1. else alpha
