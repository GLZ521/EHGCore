#! /bin/bash

script_dir=$(cd "$(dirname "$0")"; pwd)
source_dir=$script_dir/../../

build_type=$1
echo $build_type
if [ -z "$build_type" ]; then
    build_type="Release"
fi

buildroot_profile=$2
if [ -z "$buildroot_profile" ]; then
    buildroot_profile=${script_dir}/3588_buildroot_profile
fi

conan_cache_dir=${source_dir}/.conan
rm -rf ${conan_cache_dir}
if [ ! -d "$conan_cache_dir" ] ;then
    mkdir ${conan_cache_dir}
fi


cp ${script_dir}/conanfile.txt ${conan_cache_dir}
cd ${conan_cache_dir}
# buildroot_profile=${script_dir}/3588_buildroot_profile
conan install . \
    -of=$build_type \
    -b=missing -s \
    build_type=$build_type \
    --profile:build=default \
    --profile:host=$buildroot_profile \
    -g=CMakeToolchain \