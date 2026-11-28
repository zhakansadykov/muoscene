"""config.registry — not needed in version 0.1.

A type of object is chosen by the field `kind` of its mapping, among the members of a union of
the schema (`muoscene.config.schema`): one detector type, two scenes, four bodies, three shapes,
three grids. A registry that maps names to implementations comes when a type can be added from
outside the package (straw telescopes, readers of other scanning outputs).
"""
