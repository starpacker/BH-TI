using Test
const target=joinpath(@__DIR__,"../src/jl/p4_contour_schedule.jl")
@test isfile(target)
if isfile(target)
 include(target)
 @testset "resumed contour keeps global64-node geometry" begin
  windows=[P4ContourSchedule.node_window(64,a,b) for (a,b) in ((0,40),(40,48),(48,56),(56,64))]
  @test vcat(collect.(windows)...)==collect(0:63)
  @test collect(windows[2])==collect(40:47)
  @test_throws ArgumentError P4ContourSchedule.node_window(64,40,65)
  @test_throws ArgumentError P4ContourSchedule.node_window(64,48,40)
 end
end
