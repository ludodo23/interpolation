import os
from pathlib import Path
import re

from conan import ConanFile
from conan.tools.cmake import CMake, cmake_layout
from conan.tools.build import can_run


class InterpolationTestConan(ConanFile):
    settings = "os", "compiler", "build_type", "arch"
    generators = "CMakeDeps"

    def generate(self):
        from conan.tools.cmake import CMakeToolchain
        dep = self.dependencies["interpolation"]
        tc = CMakeToolchain(self)
        tc.variables["EXPECT_EIGEN"] = bool(dep.options.with_eigen)
        tc.generate()
        root = Path(dep.package_folder)
        header = root / "include" / "interpolation" / "version.hpp"
        match = re.search(r'#define INTERPOLATION_VERSION\s+"([^"]+)"', header.read_text())
        if not match or match.group(1) != str(dep.ref.version):
            raise RuntimeError("Package version differs from header")
        for name in ("LICENSE.en", "LICENSE.fr"):
            if not (root / "licenses" / name).is_file():
                raise RuntimeError("Missing packaged license: " + name)
        for name in ("tracy", "catch2"):
            if any(str(d.ref.name).lower() == name for d in self.dependencies.host.values()):
                raise RuntimeError("Development dependency leaked: " + name)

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