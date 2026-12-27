# # [Mixing and movement](@id mixing)
#
# This page is for anyone who wants a renewal model with groups of people.
# It assumes you have read [Groups and how they meet](@ref groups), and know that a renewal model gets new infections from earlier ones.
# The numbers are made up.
#
# ## Who infects whom
#
# Here people work in both places, and children go to school in their own.

using ComposableStructure, ComposableRecurrences, LinearAlgebra
using DataFramesMeta, AlgebraOfGraphics, CairoMakie

age = strata(
    :age => ["Child", "Adult"];
    home = [2.0 1.0; 1.0 1.5], work = [0.0 0.0; 0.0 5.0],
    school = [7.0 0.6; 0.6 0.3]
)
place = strata(
    :place => ["North", "South"];
    home = I, work = [0.9 0.1; 0.1 0.9], school = I
)
people = age * place

# `mixing` gives the infections in every group, by row, from one infected person in each group, by column.
# R is the number of people that person infects, and the contacts only say whom.

R = [1.6, 1.1, 1.6, 1.1]
K = mixing(people, R)

# Each column adds up to that group's R.
#
# The matrix is the coupling of a `Recurrence` from [ComposableRecurrences](https://composablerecurrences.epiaware.org/dev/), which runs the model.
# The generation time is the share of infections 1, 2, 3 and 4 days after infection.
# The outbreak starts with 10 infected adults in the north.

generation_time = [0.2, 0.4, 0.3, 0.1]
start = zeros(4, 4)
start[2, 4] = 10
infections = Recurrence(generation_time; coupling = K)(
    1.0; history = start, stop = 40
)

function by_day(infections, run = "")
    days = [@transform(DataFrame(people), :day = d) for d in axes(infections, 2)]
    return @transform(
        reduce(vcat, days), :infections = vec(infections), :run = run
    )
end
draw(
    data(by_day(infections)) *
        mapping(
        :day => "Day", :infections => "Infections";
        color = :age => "Age", col = :place
    ) * visual(Lines, linewidth = 2)
)

# The south follows the north, as only adults at work carry infection between them.
#
# ## Contacts that change over time
#
# `mixing` fixes how many people each person infects, so closing schools would only change whom.
# When fewer contacts should mean fewer infections, multiply the contacts by the chance that one of them leads to an infection.
# A scale with a number for each day gives a matrix for each day, and `TimeVarying` passes them to the model.
#
# The function takes the chance and the scale of school contacts, which are the parameters a fit would estimate.
# `school_open` is 1 when schools are open and 0 when they are closed, from day 15 to 28.

school_open = [15 <= day <= 28 ? 0.0 : 1.0 for day in 1:40]
function outbreak(chance, school)
    C = contacts(people; school = school .* school_open)
    model = Recurrence(generation_time; coupling = TimeVarying(chance .* C))
    return model(1.0; history = start, stop = 40)
end

runs = vcat(
    by_day(outbreak(0.16, 1.0), "As surveyed"),
    by_day(outbreak(0.16, 0.5), "Half")
)
draw(
    data(@subset(runs, :place .== "North")) *
        mapping(
        :day => "Day", :infections => "Infections";
        color = :age => "Age", col = :run => "School contacts"
    ) * visual(Lines, linewidth = 2);
    axis = (; yscale = log10)
)

# Infections in children fall when schools close, and grow again when they open.
# With half the contacts at school, closing them matters less.
#
# ## Visiting and moving
#
# People who visit come back each day, so they are contacts, while people who move stay, so they are moves.
#
# Here people from the north either have a fifth of their contacts in the south, or move there at a rate of 0.2 a day.
# `movement` says where people are after some days.

visiting = strata(:place => ["North", "South"], [0.8 0.2; 0.2 0.8])
moving = strata(
    :place => ["North", "South"], I; moves = [("North" => "South") => 0.2]
)

days = 0:14
in_south = vcat(
    DataFrame(
        day = days, people = "Visit",
        share = [(mixing(visiting) * movement(visiting, d))[2, 1] for d in days]
    ),
    DataFrame(
        day = days, people = "Move",
        share = [(mixing(moving) * movement(moving, d))[2, 1] for d in days]
    )
)
draw(
    data(in_south) *
        mapping(
        :day => "Days since infection in the north",
        :share => "Share of infections in the south";
        color = :people => "People"
    ) * visual(ScatterLines, linewidth = 2)
)

# For visitors the share is the same every day, and for movers it grows with the time they have had to move.
#
# ## A renewal model in which people move
#
# Someone infected five days ago has had five days to move, and infects people from wherever they are by then.
# `by_lag` works that out for each day since infection, and `Pairwise` passes it to the model.

flows = [("North" => "South") => p -> p.age == "Adult" ? 0.1 : 0.02]
people = age * strata(
    :place => ["North", "South"];
    home = I, work = I, school = I, moves = flows
)
A = by_lag(mixing(people, R), movement(people), generation_time)
moved = Recurrence(Pairwise(A))(1.0; history = start, stop = 40)
draw(
    data(by_day(moved)) *
        mapping(
        :day => "Day", :infections => "Infections";
        color = :age => "Age", col = :place
    ) * visual(Lines, linewidth = 2)
)

# People only meet within a place, so the first infections in the south come from people who moved there.
# The south overtakes the north, as nobody moves back.
#
# The rates can be parameters too.
# Give a move a rate of 1 and `movement(people; place = rate)` multiplies it.
#
# A model counts time in steps, and people move and infect within them, so shorter steps are closer to real time.
