defmodule Bammetrics.MixProject do
  use Mix.Project

  def project do
    [
      app: :bammetrics,
      version: "0.37.0",
      elixir: "~> 1.18",
      start_permanent: Mix.env() == :prod,
      deps: deps(),
      description:
        "BAMmetrics: Picard-identical BAM QC in process through a Rustler NIF, or over the CLI in a Port",
      package: package()
    ]
  end

  def application, do: [extra_applications: [:logger]]

  defp deps, do: [{:rustler, "~> 0.38.0", runtime: false}]

  # Build only (EQ9): nothing is published. The NIF crate depends on
  # crates/embed by path, so the package builds inside a checkout only.
  defp package do
    [
      licenses: ["MIT", "Apache-2.0"],
      links: %{"GitHub" => "https://github.com/nuin/bammetrics"},
      files:
        ~w(lib native/bammetrics_nif/src native/bammetrics_nif/Cargo.toml native/bammetrics_nif/Cargo.lock mix.exs README.md)
    ]
  end
end
