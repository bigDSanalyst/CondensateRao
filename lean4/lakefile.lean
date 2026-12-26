import Lake
open Lake DSL

package condensaterao where
  version := v!"1.1.0"

@[default_target]
lean_lib CondensateRao where
  roots := #[`CondensateRao]
