ExUnit.start(timeout: 600_000)

defmodule Fixture do
  @moduledoc "The language fixture of bindings/fixture/README.md."

  def repo, do: System.get_env("BAMMETRICS_REPO") || Path.expand("../../..", __DIR__)
  def cli, do: System.get_env("BAMMETRICS_CLI") || Path.join(repo(), "target/release/bammetrics")
  def bam, do: Path.join(repo(), "tests/data/markdup.bam")

  @names ~w(s.insert_size_metrics s.marked.bai s.marked.bam s.marked.duplication_metrics s.quality_yield_metrics)
  def names, do: @names

  @doc "The library's steps of the fixture chain."
  def steps(prefix) do
    [
      "mark-duplicates",
      "insert-size",
      "quality-yield",
      %{"verb" => "write", "options" => %{"output" => prefix <> ".marked.bam", "index" => true}}
    ]
  end

  @doc "The same steps as the CLI's argv, one list per step."
  def step_argv(prefix) do
    [
      ["mark-duplicates"],
      ["insert-size"],
      ["quality-yield"],
      ["write", prefix <> ".marked.bam", "--index"]
    ]
  end

  @doc "Runs the fixture chain through the CLI in a Port; returns the prefix."
  def cli_chain(dir) do
    prefix = Path.join(dir, "s")
    {0, _} = Bammetrics.Port.chain(bam(), step_argv(prefix), output: prefix, bin: cli())
    prefix
  end

  @doc "Name to bytes, the `# Started on:` lines dropped."
  def snapshot(dir) do
    for name <- File.ls!(dir), into: %{} do
      lines = dir |> Path.join(name) |> File.read!() |> :binary.split("\n", [:global])
      {name, lines |> Enum.reject(&String.starts_with?(&1, "# Started on:")) |> Enum.join("\n")}
    end
  end

  def clear(dir), do: dir |> File.ls!() |> Enum.each(&File.rm!(Path.join(dir, &1)))

  @doc "The 600,000-read SAM of the cancel fixture, written into `dir`."
  def big_sam(dir) do
    sam = Path.join(dir, "big.sam")
    {_, 0} = System.cmd("python3", [Path.join(repo(), "bindings/fixture/make_big_sam.py"), sam])
    sam
  end

  def tmp_dir(name) do
    dir =
      Path.join(System.tmp_dir!(), "bammetrics-ex-#{name}-#{System.unique_integer([:positive])}")

    File.rm_rf!(dir)
    File.mkdir_p!(dir)
    dir
  end
end
