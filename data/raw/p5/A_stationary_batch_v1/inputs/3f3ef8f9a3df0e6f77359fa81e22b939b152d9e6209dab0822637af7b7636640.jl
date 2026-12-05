include(joinpath(ENV["P5_CORE_SNAPSHOT"],"src/jl/p5_absorption.jl"))
for line in readlines(ARGS[1])[2:end]
    profile,prefix=split(line,',')
    println("START_ACTUAL_CASE ",prefix);flush(stdout)
    p5_absorption(profile,prefix)
    println("END_ACTUAL_CASE ",prefix);flush(stdout)
    GC.gc()
end
