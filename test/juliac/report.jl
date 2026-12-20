"""
    report(label, values)

Write one canonical output line `label: value value ...` to stdout.

`run.jl` compares the lines printed by Julia with the lines printed by the
trimmed binary, so every value is printed with `print`, which gives the same
text as `string` in both code paths (shortest round-trip floats). Writing the
values one by one (instead of `join(string.(values), " ")`) also avoids the
`AnnotatedString` produced by `join` in some cases, whose printing uses
`Core.invoke_in_world`, a builtin JuliaC cannot verify (`--trim=safe`).
Labels therefore must not contain `": "`.
"""
function report(label, values)
    print(Core.stdout, label, ": ")
    first_value = true
    for value in values
        first_value || print(Core.stdout, " ")
        first_value = false
        print(Core.stdout, value)
    end
    print(Core.stdout, "\n")
    return nothing
end
