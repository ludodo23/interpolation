import os
import re
from pathlib import Path

from conan import ConanFile
from conan.tools.cmake import CMake, CMakeToolchain, cmake_layout
from conan.tools.build import can_run


class InterpolationTestConan(ConanFile):
    settings = "os", "compiler", "build_type", "arch"
    generators = "CMakeDeps"

    def generate(self):
        dep = self.dependencies["interpolation"]
        tc = CMakeToolchain(self)
        tc.variables["EXPECT_EIGEN"] = bool(dep.options.with_eigen)
        tc.generate()
        root = Path(dep.package_folder)
        header = root / "include" / "interpolation" / "version.hpp"
        match = re.search(r'#define INTERPOLATION_VERSION\s+"([^"]+)"',
                          header.read_text(encoding="utf-8"))
        if not match or match.group(1) != str(dep.ref.version):
            raise RuntimeError(f"Packaged version header differs from package "
                               f"version {dep.ref.version}")
        for name in ("LICENSE.en", "LICENSE.fr"):
            if not (root / "licenses" / name).is_file():
                raise RuntimeError("Missing packaged license: " + name)

    def requirements(self):
        self.requires(self.tested_reference_str)

    def build(self):
        cmake = CMake(self)
        cmake.configure()
        cmake.build()

    def layout(self):
        cmake_layout(self)

    def test(self):
        if can_run(self):
            cmd = os.path.join(self.cpp.build.bindir, "example")
            self.run(cmd, env="conanrun")
