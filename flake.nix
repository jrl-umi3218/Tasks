{
  description = "The Tasks library is designed to make real-time control for kinematics tree and list of kinematics tree.";

  inputs.mc-rtc-nix.url = "github:mc-rtc/nixpkgs";

  outputs =
    inputs:
    inputs.mc-rtc-nix.lib.mkFlakoboros inputs (
      { lib, ... }:
      let
        cppStandards = [
          "17"
          "20"
        ];
        mkCppOverlay = std: _final: prev: {
          tasks = prev.tasks.overrideAttrs {
            cmakeFlags = (prev.tasks.cmakeFlags or [ ]) ++ [ "-DCMAKE_CXX_STANDARD=${std}" ];
          };
        };
      in
      {
        overrideAttrs.tasks =
          { drv-prev, pkgs-final, ... }:
          {
            src = lib.cleanSource ./.;
            nativeBuildInputs = (drv-prev.nativeBuildInputs or [ ]) ++ [ pkgs-final.jrl-cmakemodules ];
          };
        extends = lib.foldl' (acc: std: acc // { "cpp${std}" = mkCppOverlay std; }) { } cppStandards;
      }
    );
}
