using NetworkDynamics
using NetworkDynamics: SubtaskError
using Test

using NetworkDynamics: SpinTask

function busysleep(s)
    starttime = time()
    a = Ref(rand())
    while time() < starttime + s
        a[] = sin(a[])*cos(a[])+rand()
    end
    s
end

t1 = SpinTask("sleep 1") do io
    busysleep(5)
    println(io, "slept 1 second")
    return "from sleep1"
end
t2 = SpinTask("sleep 2") do io
    busysleep(3)
    println(io, "slept 2 seconds")
    return "from sleep2"
end
t3 = SpinTask("sleep 3") do io
    busysleep(3.5)
    # println(io, "slept 3 second")
    return "from sleep3"
end
t4 = SpinTask("sleep 4") do io
    busysleep(4)
    println(io, "slept 4 seconds")
    return "from sleep4"
end
t5 = SpinTask("error task") do io
    busysleep(2.5)
    println(io, "this will error")
    error("intentional error")
end

tasks = [t1, t2, t3, t5, t4]
tasks_noerr = [t1, t2, t3, t4]

@test_throws ErrorException NetworkDynamics.run_sequential([t2,t5,t4])
@test_throws SubtaskError NetworkDynamics.run_plain(tasks)
NetworkDynamics.run_plain(tasks_noerr)

@testset "sequential output is streamed below a headline" begin
    buf = IOBuffer()
    sofar() = String(take!(copy(buf)))
    seen = String[] # what is printed while the tasks still run

    silent = SpinTask(io -> (push!(seen, sofar()); 1.0), "silent")
    printing = SpinTask("prints") do io
        print(io, "\n - first\n")
        push!(seen, sofar())
        print(io, " - second\n")
        nothing
    end
    warning = SpinTask(io -> (print(io, " - warning"); 2.0), "warns ")
    tasks = [silent, printing, warning]

    NetworkDynamics.run_sequential(buf, tasks; verbose=true)
    @test seen == ["silent ", "silent ✓ 1.0\nprints \n - first\n"]
    @test String(take!(buf)) == """
        silent ✓ 1.0
        prints\x20
         - first
         - second
         ✓

        warns \x20
         - warning
         ✓ 2.0

        """

    # only tasks with output get a headline
    empty!(seen)
    NetworkDynamics.run_sequential(buf, tasks; verbose=false)
    @test seen == ["", "prints \n - first\n"]
    @test String(take!(buf)) == """
        prints\x20
         - first
         - second
         ✓

        warns \x20
         - warning
         ✓ 2.0

        """

    failing = SpinTask(io -> error("intentional error"), "fails")
    @test_throws ErrorException NetworkDynamics.run_sequential(buf, [failing]; verbose=false)
    @test String(take!(buf)) == "fails ✗\n"

    failing = SpinTask(io -> (println(io, " - hint"); error("intentional error")), "fails")
    @test_throws ErrorException NetworkDynamics.run_sequential(buf, [failing]; verbose=false)
    @test String(take!(buf)) == "fails \n - hint\n ✗\n"
end

#=
not fancy printing test on ci
@test_throws SubtaskError NetworkDynamics.run_fancy(tasks)
NetworkDynamics.run_fancy(tasks_noerr)

tasks = [SpinTask((io)->busysleep(rand(1:0.1:2)), "Task $i") for i in 1:30]
NetworkDynamics.run_fancy(tasks)
=#
