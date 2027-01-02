from pathlib import Path

from conan import ConanFile
from conan.tools.files import copy, get
from conan.tools.build import check_min_cppstd


class InterpolationConan(ConanFile):
    name = "interpolation"
    version = "1.0.0"
    package_type = "header-library"
    license = "CECILL-C"
    url = "https://github.com/ludodo23/interpolation"
    homepage = url
    description = "Header-only C++14 scientific interpolation library"
    topics = ("interpolation", "numerical-methods", "scientific-computing")

    settings = "os", "arch", "compiler", "build_type"

    options = {"with_eigen": [True, False]}
    default_options = {"with_eigen": False}

    def source(self):
        get(self, f"{self.url}/archive/refs/tags/v{self.version}.tar.gz",
            destination=self.source_folder, strip_root=True)

    def requirements(self):
        if self.options.with_eigen:
            self.requires("eigen/[^3.4.0]", transitive_headers=True)

    def validate(self):
        check_min_cppstd(self, 14)

    def package(self):
        copy(self, "*", src=Path(self.source_folder) / "include",
             dst=Path(self.package_folder) / "include")
        copy(self, "LICENSE.*", src=self.source_folder,
             dst=Path(self.package_folder) / "licenses")

    def package_id(self):
        self.info.settings.clear()

    def package_info(self):
        self.cpp_info.set_property("cmake_file_name", "interpolation")
        self.cpp_info.set_property("cmake_target_name", "interpolation::interpolation")
        if self.options.with_eigen:
            self.cpp_info.defines.append("INTERPOLATION_WITH_EIGEN=1")
        self.cpp_info.bindirs = []
        self.cpp_info.libdirs = []
