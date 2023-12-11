#!/bin/bash

# shellcheck disable=SC2034
function get_fft(){
  ffw_file_name=fftw-3.3.10.tar.gz
  fft_folder_name=fftw-3.3.10
  if [ -d ${fft_folder_name} ]; then
      rm -rf ${fft_folder_name}
  fi

  if [ -f ${ffw_file_name} ]; then
    rm ${ffw_file_name}
  fi

  wget https://fftw.org/${ffw_file_name} -O ${ffw_file_name}

  mkdir ${fft_folder_name}
  tar -zxvf ${ffw_file_name}  --strip-components 1  -C ${fft_folder_name}
  rm ${ffw_file_name}
}

function get_eigen() {
  eigen_folder_name=eigen
  if [ -d ${eigen_folder_name} ]; then
    rm -rf ${eigen_folder_name}
  fi
  eigen_version="3_4_0"
  commit_log_id=3147391d9
  git clone git@gitlab.com:libeigen/eigen.git
  # shellcheck disable=SC2164
  cd ${eigen_folder_name}
  git checkout ${commit_log_id}
}

get_fft
get_eigen



