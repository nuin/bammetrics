defmodule Bammetrics.Port do
  @moduledoc """
  The bammetrics CLI as an OS process in a Port. A crash or an OOM kill of
  the command ends that process only, never the VM.

  The binary is `opts[:bin]`, else `BAMMETRICS_CLI`, else `bammetrics` on
  `PATH`. Standard error is merged into the output.
  """

  @doc "Run the CLI with `argv`; returns `{exit_status, output}`."
  @spec run([String.t()], keyword()) :: {non_neg_integer(), binary()}
  def run(argv, opts \\ []) do
    port =
      Port.open({:spawn_executable, executable(opts)}, [
        :binary,
        :exit_status,
        :stderr_to_stdout,
        args: argv,
        cd: Keyword.get(opts, :cd, File.cwd!())
      ])

    collect(port, [])
  end

  @doc """
  `bammetrics chain SOURCE [-o OUTPUT] + STEP ...`: each step is a list of
  its words, `["write", "out.bam", "--index"]`. Returns `{exit_status, output}`.
  """
  @spec chain(String.t(), [[String.t()] | String.t()], keyword()) :: {non_neg_integer(), binary()}
  def chain(source, steps, opts \\ []) do
    output = if prefix = opts[:output], do: ["-o", prefix], else: []
    run(["chain", source] ++ output ++ Enum.flat_map(steps, &["+" | List.wrap(&1)]), opts)
  end

  defp executable(opts) do
    opts[:bin] || System.get_env("BAMMETRICS_CLI") || System.find_executable("bammetrics") ||
      raise ArgumentError,
            "bammetrics: no CLI (pass :bin, set BAMMETRICS_CLI or put bammetrics on PATH)"
  end

  defp collect(port, acc) do
    receive do
      {^port, {:data, data}} -> collect(port, [acc, data])
      {^port, {:exit_status, status}} -> {status, IO.iodata_to_binary(acc)}
    end
  end
end
