//
// Created by JasonChen on 2023/11/9.
//
#include <file_utils.h>

void get_matrix_file_row_col(string file_path,int &row, int &col){
    /*
     1 1 1 1
     2 2 2 2
     3 3 3 3
     */
    ifstream f(file_path) ;
    if (!f.good()){
        DEBUG("invalid file path:" << file_path) ;
        return ;
    }
    string line ;
    while(getline(f,line)){
        row++ ;
        if (row > 1){
            continue;
        }
//        DEBUG(" file row :: "<<row) ;
        char *str = strdup(line.c_str());
        const char* d = "  ,";
        char *p;
        p = strtok(str, d);

        while (p != NULL) {
            p = strtok(NULL, d);
            col++ ;
        }
//        DEBUG(" file row :: "<<row) ;
    }
//    DEBUG(" file row1 :: "<<row) ;
//    DEBUG(" file row1 :: "<<row) ;
}

string get_current_process_path(){
#ifndef ANDROID
    char *current_process_path = nullptr ;
    current_process_path = getcwd(nullptr,0) ;
    puts(current_process_path) ;
    string current_process_path_str = current_process_path ;
    free(current_process_path) ;
    current_process_path = nullptr ;
    return current_process_path_str ;
#else
    return "/sdcard/Android/data/com.flexmatrix.emg.fetalheart/files/emg/device" ;
#endif
}

float byte2float(unsigned char *bytes, int size){
    assert( 4 == size) ;
    float result  ;
    memcpy(&result, bytes,sizeof(float)) ;
    return result ;
}

float byte2float_big_endian(unsigned char *bytes, int size){
    assert( 4 == size) ;
    assert(nullptr != bytes) ;
    unsigned char t ;
    t = bytes[0] ;
    bytes[0] = bytes[3];
    bytes[3] = t;
    t = bytes[1];
    bytes[1] = bytes[2];
    bytes[2] = t;
    return byte2float(bytes, size) ;
}

string concat_path(string root_path, int n, ...){
    va_list args ;
    va_start(args,n) ;
    while (n--){
        const char *temp = va_arg(args, const char *) ;

#ifdef _WIN32
        root_path.append("\\").append(temp) ;
#else
        root_path.append("/").append(temp) ;
#endif
    }
    va_end(args) ;
    return root_path ;
}

bool is_custom_file(const string file_suffix, const string format){
    if (nullptr == file_suffix.c_str()){
        cout << "invalid file -> " << file_suffix<<endl ;
        return false ;
    }
#ifndef _WIN32
    if(strcasecmp(file_suffix.c_str(),format.c_str()) != 0) {
        cout << "invalid suffix, should be .filter . -> " << file_suffix << endl ;
        return false ;
    }
#else
    if (stricmp(file_suffix.c_str(),format.c_str())){
        cout << "invalid suffix, should be .filter . -> " << file_suffix << endl ;
        return false ;
    }
#endif
    return true ;
}

bool is_valid_data(string root_dir,const string& name, const string valid_suffix){
    if (!strcmp(name.c_str(), ".") || !strcmp(name.c_str(),"..")){
        return false ;
    }
    string file_path = concat_path(root_dir,1,name.c_str()) ;
#ifndef _WIN32
    struct stat stat_buf{} ;
    if (stat(file_path.c_str(), &stat_buf) == -1){
        cout << "Get stat on " << file_path<< " Error: "<<  strerror(errno) << endl;
        return false ;
    }
    if(!S_ISREG(stat_buf.st_mode)){
        cout << "< " << file_path << " > not file!!" << endl ;
        return false ;
    }
#else

#endif
    const char *suffix = strrchr(name.c_str(),'.') ;
    if (nullptr == suffix){
        return false ;
    }
    return is_custom_file(suffix, valid_suffix) ;
}

bool folder_exist(string &folder_path){
    ifstream  f(folder_path.c_str()) ;
    return f.good() ;
}

void make_dir(string &folder_path){
    mkdir(folder_path.c_str(), S_IRWXU | S_IRWXG | S_IROTH | S_IXOTH) ;
}

#ifndef _WIN32
void linux_get_dataset_in_dir(const string& dataset_path,list<string> &file_list,const bool is_filter){
    DIR *p_dataset_dir ;
    if ( (p_dataset_dir = opendir(dataset_path.c_str())) == nullptr){
        std::cout << "open folder < " <<  dataset_path << " > failed" << std::endl ;
        return  ;
    }

    struct dirent *p_dirent ;
    while (nullptr != (p_dirent = readdir(p_dataset_dir))){
        string valid_suffix = is_filter?".filter":".deflate" ;
        if (!is_valid_data(dataset_path,p_dirent->d_name, valid_suffix)){
            cout << " Invalid file: " << p_dirent->d_name << " need suffix:" << valid_suffix << endl ;
            continue;
        }
        string sub_file_path = concat_path(dataset_path,1,p_dirent->d_name) ;
        file_list.push_back(sub_file_path) ;
    }
    closedir(p_dataset_dir) ;
}
#else
void win_get_dataset_in_dir(const string& dataset_path,list<string> &file_list,const bool is_filter){
    string search_path =  concat_path(dataset_path, 1, "*.*") ;
    WIN32_FIND_DATA file_info ;
    HANDLE handle = FindFirstFile(search_path.c_str(), &file_info) ;
    if (INVALID_HANDLE_VALUE == handle){
        cout << dataset_path << " is empty" << endl ;
        return ;
    }
    if (is_valid_data(dataset_path,file_info.cFileName, is_filter?".filter":".deflate")){
        string sub_file_path = concat_path(dataset_path,1,file_info.cFileName) ;
        file_list.push_back(sub_file_path) ;
    }

    while(FindNextFile(handle, &file_info)){
        if (!is_valid_data(dataset_path,file_info.cFileName, is_filter?".filter":".deflate")){
            continue;
        }
        if (file_info.dwFileAttributes & FILE_ATTRIBUTE_DIRECTORY){
            cout << "< " << file_info.cFileName << " > not file!!" << endl ;
            continue ;
        }
        string sub_file_path = concat_path(dataset_path,1,file_info.cFileName) ;
        file_list.push_back(sub_file_path) ;
        cout << sub_file_path << endl ;
    }
    FindClose(handle) ;
//    string sub_file_path = concat_path(dataset_path,1,file_info.name) ;
}
#endif

void parse_filter_file(const string &file_path,vector<vector<float>> &emg_values,int channels, int start_channel_id, int imu_channel_id){
//    cout << " parsed file : " << file_path << endl ;
    ifstream is(file_path.c_str(),ifstream::binary) ;
    is.seekg(0,ios::beg) ;
//    list<float> emg_values[channels] ;
    int channel_number = -2 ;
    while (!is.eof()){
        unsigned char temp[sizeof(float)];
        is.read((char *)temp, sizeof (float)) ;
        float data = byte2float_big_endian(temp,sizeof(float));
        if ((data > start_channel_id) && (data < imu_channel_id)){
            channel_number = int(data - start_channel_id - 1);
            continue;
        }else if(data >= imu_channel_id){
            channel_number = -2 ;
            continue;
        }
        if (channel_number >= 0){
            emg_values[channel_number].push_back(data) ;
        }
    }
    is.close() ;
}

bool parse_raw_data(vector<unsigned char>  &data,vector<vector<float>> &emg_values){
    int size = data.size() ;
    if (size < 4) return false ;
    if (0xA5 != data.at(0) ){
        return false ;
    }
    if (0x5A != data.at(1)){
        return false ;
    }

    if (0xAA != data.at(size - 2) ){
        return false ;
    }
    if (0xBB != data.at(size - 1) ){
        return false ;
    }
    byte crcH = data.at(size - 4) ;
    byte crcL = data.at(size - 3) ;
    u16 crc = CrcUtils::getCrc16(data, size - 4) ;
    if (((crc >> 8) != crcH) || (((byte)crc) != crcL)){
        cout << ("Crc failed!!") << " size:" << size << endl ;
        return true ;
    }
    int message_type_pos = 2 ;
    byte message_type = (data[message_type_pos] & 0xFF);
    int pos = message_type_pos+1 ;
    byte serialNumber1 = data.at(pos++) ;
    byte serialNumber2 = data.at(pos++) ;
    byte serialNumber3 = data.at(pos++) ;
    byte serialNumber4 = data.at(pos++) ;
    int packageSerialNumber = (int) (
            ((serialNumber1 & 0xFF) << 24 ) |
            ((serialNumber2 & 0xFF) << 16 ) |
            ((serialNumber3 & 0xFF) << 8 ) |
            (serialNumber4 &0xFF)
    );
    int originSize = (int) (data.at(pos++) & 0xFF) ;
    int dataGroup = (int) (data.at(pos++) & 0xFF) ;
    int dataSize = originSize - IMU_DATA_SIZE - TOUCH_STATUS_SIZE;
    if (0 != (dataSize % (EMG_SINGLE_CHANNEL_DATA_LENGTH*dataGroup))){
        cout << "Invalid data group: "<< dataGroup<<"  data size:"<< dataSize;
        return true ;
    }
    int index = pos+IMU_DATA_SIZE + TOUCH_STATUS_SIZE ;
    for (int i = 0; i < dataSize;) {
        for (int j = 0; j < CHANNELS * EMG_SINGLE_CHANNEL_DATA_LENGTH;) {
            int dataPos1 = index + i+j;
            int dataPos2 = dataPos1 + 1;
            int dataPos3 = dataPos2 + 1;
            int originData = (((data.at(dataPos1 )&0xFF) << 16) | ((data.at(dataPos2 ) & 0xFF) << 8) | (data.at(dataPos3 ) & 0xFF));
            if(originData&0x800000) {
                originData = -(0x1000000 - originData);
            }

            float emgValues = (((float)originData)/8388607.0/24.0)*4500.0 ;
            int channelNumber = j/3 ;
            emg_values[channelNumber].push_back(emgValues) ;
            j+=3 ;
        }
        i += CHANNELS * EMG_SINGLE_CHANNEL_DATA_LENGTH;
    }
    return true  ;
}

void parse_raw_file(const string &file_path,vector<vector<float>> &emg_values,int channels){
//    cout << " parsed file : " << file_path << endl ;
    ifstream is(file_path.c_str(),ifstream::binary) ;

    is.seekg(0,ios::beg) ;
    vector<unsigned char> temp ;
    while (!is.eof()){
        unsigned char b;
        is.read((char *)&b, sizeof (char)) ;
        temp.push_back(b) ;
        if(parse_raw_data(temp,emg_values))
            temp.clear() ;
    }
    is.close() ;
}

void parse_dataset(const string dataset_path,bool is_filter,vector<vector<float>> &emg_values, int channels, int start_channel_id, int imu_channel_id){
    cout << "current dataset path:" << dataset_path << endl ;
    if (access(dataset_path.c_str(),0)){
        cout << "current dataset path:" << dataset_path << " not exist" << endl ;
        return ;
    }
    list<string> file_list ;
#ifndef _WIN32
    linux_get_dataset_in_dir(dataset_path,file_list,is_filter) ;
#else
    win_get_dataset_in_dir(dataset_path,file_list,is_filter) ;
#endif
    file_list.sort(less<string>()) ;
    for (const string& file_path : file_list) {
        if (is_filter)
            parse_filter_file(file_path, emg_values,channels,  start_channel_id,  imu_channel_id) ;
        else
            parse_raw_file(file_path, emg_values,channels) ;
    }
#if DEBUG_PARSE_FILE
    string test ;
    for (int i = 0; i < CHANNELS; ++i) {
        test.append("\r\n") ;
        test.append(to_string(i)).append(" -> ") ;
        for (float f : emg_values[i]) {
            test.append(to_string(f)).append(",") ;
        }
    }
    cout << test << endl ;
#endif
}

void test_file_utils(){
    string current_process_path = get_current_process_path() ;
    string dataset_path = concat_path(current_process_path, 1, "data") ;
    cout << "current dataset path:" << dataset_path << endl ;
    if (access(dataset_path.c_str(),0)){
        cout << "current dataset path:" << dataset_path << " not exist" << endl ;
        return ;
    }
    list<string> file_list ;
#ifndef _WIN32
//    linux_get_dataset_in_dir(dataset_path,file_list) ;
#else
    win_get_dataset_in_dir(dataset_path,file_list,false) ;
#endif
    file_list.sort(less<string>()) ;
    for (const string& file_path : file_list) {
//        parse_filter_file(file_path) ;
    }
}