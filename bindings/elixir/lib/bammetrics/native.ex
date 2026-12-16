defmodule Bammetrics.Native do
  @moduledoc false
  use Rustler, otp_app: :bammetrics, crate: :bammetrics_nif

  # Rustler copies every cdylib cargo reports into priv/native, so the
  # dependency's own library (bammetrics_embed.so, about 107 MB) lands
  # beside the NIF. Only the NIF is loaded; remove the other.
  File.rm(Path.join(["priv", "native", "bammetrics_embed.so"]))

  def start(_name, _args), do: :erlang.nif_error(:nif_not_loaded)
  def await_reply(_job), do: :erlang.nif_error(:nif_not_loaded)
  def cancel(_job), do: :erlang.nif_error(:nif_not_loaded)
  def finished(_job), do: :erlang.nif_error(:nif_not_loaded)
end
