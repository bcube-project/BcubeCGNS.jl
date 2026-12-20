"""
    enum_to_string(enum_value::Enum)

Return the string name of an `@enum` value.

https://discourse.julialang.org/t/enums-to-string-string-to-enum-a-simple-guide-to-use-enums-strings/126044

The former `string_to_enum` helper, which relied on `eval(Symbol(str))`, has
been removed: runtime `eval` is incompatible with JuliaC trimming. String to
label conversion uses the precomputed `STRING_TO_CGNS_LABEL` dictionary.
"""
enum_to_string(enum_value::Enum) = string(Symbol(enum_value))
