defmodule Bammetrics do
  @moduledoc """
  BAMmetrics in process, through a Rustler NIF over `bammetrics-embed`.

  Every call returns `{:ok, reply}` with the `embed-1` reply as a map with
  string keys, or `{:error, %{kind:, message:, exit_code:, reply:}}` where
  `kind` is `"usage"` (exit 2), `"input"` (exit 1), `"internal"` (exit 1)
  or `"cancelled"` (exit 130) and `reply` is the whole reply map.

  A call runs on a thread of the library; `await/1` blocks a dirty CPU
  scheduler until it returns, so more concurrent awaits than dirty CPU
  schedulers queue. `cancel/1` runs on a normal scheduler and returns at
  once. A job whose last holder exits is cancelled and joined on a library thread,
  which leaves no file of the call. A crash inside the library takes the
  VM with it; `Bammetrics.Port` runs the CLI as an OS process instead.
  """

  alias Bammetrics.Native

  @typedoc "A call: the export's name and its arguments."
  @type call ::
          :version
          | :tools
          | {:run_tool, String.t(), map()}
          | {:chain, String.t(), list(), map()}
          | {:qc, [String.t()]}
          | {:check, [String.t()]}
          | {:report, [String.t()]}
          | {:read_table, String.t()}

  @type result ::
          {:ok, map()}
          | {:error, %{kind: String.t(), message: String.t(), exit_code: integer(), reply: map()}}

  @doc "The library's version object (`rows.version`, `rows.abi`)."
  @spec version() :: result()
  def version, do: run(:version)

  @doc "The tools the library runs."
  @spec tools() :: result()
  def tools, do: run(:tools)

  @doc "One Picard tool: `args` maps Picard keys to values."
  @spec run_tool(String.t(), map()) :: result()
  def run_tool(tool, args), do: run({:run_tool, tool, args})

  @doc "A chain on `source`: steps are verb names or `%{\"verb\" => ..., \"options\" => ...}`."
  @spec chain(String.t(), list(), map()) :: result()
  def chain(source, steps, options \\ %{}), do: run({:chain, source, steps, options})

  @doc "The `qc` command, its arguments as on the command line."
  @spec qc([String.t()]) :: result()
  def qc(args), do: run({:qc, args})

  @doc "The `check` command, its arguments as on the command line."
  @spec check([String.t()]) :: result()
  def check(args), do: run({:check, args})

  @doc "The `report` command, its arguments as on the command line."
  @spec report([String.t()]) :: result()
  def report(args), do: run({:report, args})

  @doc "A metrics file (Picard text, JSON or Parquet) as the `bammetrics.metrics/1` object in `rows`."
  @spec read_table(String.t()) :: result()
  def read_table(path), do: run({:read_table, path})

  @doc """
  Start `call` as a job and return the job resource. Raises
  `ArgumentError` for a call the library does not have.
  """
  @spec start(call()) :: reference()
  def start(call) do
    {name, texts} = texts(call)
    Native.start(name, texts)
  end

  @doc "Block until the job's call returns; every await gives the same result."
  @spec await(reference()) :: result()
  def await(job), do: job |> Native.await_reply() |> result()

  @doc "Ask the job's call to stop; returns at once. A finished job keeps its reply."
  @spec cancel(reference()) :: :ok
  def cancel(job), do: Native.cancel(job)

  @doc "True once the job's call returned, so `await/1` does not block."
  @spec finished?(reference()) :: boolean()
  def finished?(job), do: Native.finished(job)

  defp run(call), do: call |> start() |> await()

  defp texts(:version), do: {"version", []}
  defp texts(:tools), do: {"tools", []}
  defp texts({:run_tool, tool, args}), do: {"run_tool", [tool, JSON.encode!(args)]}

  defp texts({:chain, source, steps, options}),
    do: {"chain", [source, JSON.encode!(steps), JSON.encode!(options)]}

  defp texts({command, args}) when command in [:qc, :check, :report],
    do: {Atom.to_string(command), [JSON.encode!(args)]}

  defp texts({:read_table, path}), do: {"read_table", [path]}
  defp texts(call), do: raise(ArgumentError, "bammetrics: no call #{inspect(call)}")

  defp result(text) do
    case JSON.decode!(text) do
      %{"ok" => true} = reply ->
        {:ok, reply}

      %{"exit_code" => code, "error" => %{"kind" => kind, "message" => message}} = reply ->
        {:error, %{kind: kind, message: message, exit_code: code, reply: reply}}
    end
  end
end
