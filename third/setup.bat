@echo off
@REM call :get_fft
call :get_eigen

goto :eof

:get_fft
    set ffw_file_name=fftw-3.3.10.tar.gz
    set fft_folder_name=fftw-3.3.10

    if exist %fft_folder_name% (rd /s /q %fft_folder_name%)

    if exist %ffw_file_name% (del /s /q %ffw_file_name%)

    powershell -c "invoke-webrequest -uri https://fftw.org/%ffw_file_name% -outfile %ffw_file_name%"

    mkdir %fft_folder_name%
    tar -zxvf %ffw_file_name%  --strip-components 1  -C %fft_folder_name%
goto :eof

:get_eigen
    set eigen_folder_name=eigen
    if exist %eigen_folder_name% (rd /s /q %eigen_folder_name%)

    set eigen_version="3_4_0"
    set commit_log_id=3147391d9

    git clone git@gitlab.com:libeigen/eigen.git
    cd %eigen_folder_name%
    git checkout %commit_log_id%
goto :eof