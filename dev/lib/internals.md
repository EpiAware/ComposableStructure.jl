# Internal Documentation

Documentation for `ComposableStructure`'s internal interface.

## Contents
- [Internal Documentation](internals#Internal-Documentation)
    - [Contents](internals#contents)
    - [Index](internals#index)
    - [Internal API](internals#Internal-API)

## Index
- [`Base.filter`](#Base.filter-Tuple{Any,%20ComposableStructure.Strata})

## Internal API

Base.filter

```julia
filter(
    keep,
    people::ComposableStructure.Strata
) -> ComposableStructure.Strata

```

The groups for which `keep` is `true`, with the contacts between them.

**Arguments**
- `keep`: a function of one group, a named tuple such as `(age = :old, place = :south)`.

- `people`: the groups, from [`strata`](/lib/public#ComposableStructure.strata).

**Examples**

```julia
using ComposableStructure

people = strata(:age => [:child, :old]) * strata(:place => [:north, :south])
filter(p -> p.age == :child || p.place == :north, people).place

# output

3-element Vector{Symbol}:
 :north
 :north
 :south
```
