defmodule BammetricsTest do
  use ExUnit.Case, async: false

  setup_all do
    big = Fixture.tmp_dir("big")
    on_exit(fn -> File.rm_rf!(big) end)
    %{sam: Fixture.big_sam(big)}
  end

  setup do
    dir = Fixture.tmp_dir("case")
    on_exit(fn -> File.rm_rf!(dir) end)
    %{dir: dir}
  end

  test "version is ABI 1 at 0.46.0" do
    assert {:ok, %{"abi" => 1, "exit_code" => 0, "rows" => %{"version" => "0.46.0"}}} =
             Bammetrics.version()
  end

  test "chain equals CLI", %{dir: dir} do
    prefix = Fixture.cli_chain(dir)
    expected = Fixture.snapshot(dir)
    assert Enum.sort(Map.keys(expected)) == Fixture.names()
    Fixture.clear(dir)

    assert {:ok, reply} =
             Bammetrics.chain(Fixture.bam(), Fixture.steps(prefix), %{"output" => prefix})

    assert reply["exit_code"] == 0
    assert Fixture.snapshot(dir) == expected

    assert reply["files"] |> Enum.map(&Path.basename(&1["path"])) |> Enum.sort() ==
             Fixture.names()
  end

  test "the chain through the Port equals the NIF's files", %{dir: dir} do
    prefix = Path.join(dir, "s")

    assert {:ok, _} =
             Bammetrics.chain(Fixture.bam(), Fixture.steps(prefix), %{"output" => prefix})

    nif = Fixture.snapshot(dir)
    Fixture.clear(dir)

    assert {0, _output} =
             Bammetrics.Port.chain(Fixture.bam(), Fixture.step_argv(prefix),
               output: prefix,
               bin: Fixture.cli()
             )

    assert Fixture.snapshot(dir) == nif
    assert map_size(nif) == 5
  end

  test "read_table equals convert", %{dir: dir} do
    metrics = Fixture.cli_chain(dir) <> ".insert_size_metrics"
    assert {:ok, reply} = Bammetrics.read_table(metrics)
    {out, 0} = System.cmd(Fixture.cli(), ["convert", metrics, "--format", "json", "-o", "-"])
    assert reply["rows"] == JSON.decode!(out)
  end

  test "cancel from another thread", %{dir: dir, sam: sam} do
    prefix = Path.join(dir, "s")

    job =
      Bammetrics.start({:chain, sam, ["mark-duplicates", "quality-yield"], %{"output" => prefix}})

    waiter = Task.async(fn -> Bammetrics.await(job) end)

    canceller =
      Task.async(fn ->
        Process.sleep(100)
        running = not Bammetrics.finished?(job)
        :ok = Bammetrics.cancel(job)
        running
      end)

    first = Task.await(waiter, 30_000)
    assert Task.await(canceller) == true
    assert {:error, %{exit_code: 130, kind: "cancelled"}} = first
    assert File.ls!(dir) == []
    assert Bammetrics.await(job) == first
    assert Bammetrics.finished?(job)
  end

  test "a dropped running job ends within 1 s and leaves no file", %{dir: dir, sam: sam} do
    # The same chain left to run gives the time its files would appear.
    whole = Path.join(dir, "whole")
    File.mkdir_p!(whole)
    steps = ["mark-duplicates", "quality-yield"]

    {micros, {:ok, _}} =
      :timer.tc(fn -> Bammetrics.chain(sam, steps, %{"output" => Path.join(whole, "s")}) end)

    File.rm_rf!(whole)

    parent = self()

    {pid, ref} =
      spawn_monitor(fn ->
        job = Bammetrics.start({:chain, sam, steps, %{"output" => Path.join(dir, "s")}})
        Process.sleep(100)
        send(parent, {:running, not Bammetrics.finished?(job)})
      end)

    assert_receive {:running, true}, 5_000
    assert_receive {:DOWN, ^ref, :process, ^pid, :normal}, 5_000
    dropped = System.monotonic_time(:millisecond)
    :erlang.garbage_collect()

    assert wait_until(fn -> File.ls!(dir) == [] end, dropped + 1_000)
    assert System.monotonic_time(:millisecond) - dropped <= 1_000
    Process.sleep(max(div(micros, 1000) * 2, 1_000))
    assert File.ls!(dir) == []
  end

  test "8 concurrent chains on distinct prefixes and a cancelled ninth", %{dir: dir, sam: sam} do
    ninth_dir = Path.join(dir, "ninth")
    File.mkdir_p!(ninth_dir)

    ninth =
      Bammetrics.start(
        {:chain, sam, ["mark-duplicates", "quality-yield"],
         %{"output" => Path.join(ninth_dir, "s")}}
      )

    chains =
      for i <- 1..8 do
        Task.async(fn ->
          sub = Path.join(dir, "c#{i}")
          File.mkdir_p!(sub)
          prefix = Path.join(sub, "s")
          {Bammetrics.chain(Fixture.bam(), Fixture.steps(prefix), %{"output" => prefix}), sub}
        end)
      end

    Process.sleep(100)
    :ok = Bammetrics.cancel(ninth)
    results = Task.await_many(chains, 120_000)

    bodies =
      for {{:ok, reply}, sub} <- results do
        assert length(reply["files"]) == 5
        snap = Fixture.snapshot(sub)
        assert Enum.sort(Map.keys(snap)) == Fixture.names()
        snap["s.marked.duplication_metrics"] |> String.split("## METRICS CLASS") |> List.last()
      end

    assert length(bodies) == 8
    assert bodies |> Enum.uniq() |> length() == 1
    assert {:error, %{exit_code: 130, kind: "cancelled"}} = Bammetrics.await(ninth)
    assert File.ls!(ninth_dir) == []
  end

  test "usage error is exit 2" do
    assert {:error, %{exit_code: 2, kind: "usage", message: message}} =
             Bammetrics.chain(Fixture.bam(), ["no-such-step"], %{"output" => "/nonexistent/s"})

    assert message =~ "no-such-step"

    assert {2, _} =
             Bammetrics.Port.chain(Fixture.bam(), [["no-such-step"]],
               output: "/nonexistent/s",
               bin: Fixture.cli()
             )
  end

  test "an unknown call is refused before a job starts" do
    assert_raise ArgumentError, fn -> apply(Bammetrics, :start, [{:no_such_call, "x"}]) end
    assert_raise ArgumentError, fn -> Bammetrics.Native.start("chain", ["only the source"]) end
  end

  defp wait_until(check, deadline) do
    cond do
      check.() -> true
      System.monotonic_time(:millisecond) > deadline -> false
      true -> Process.sleep(10) && wait_until(check, deadline)
    end
  end
end
