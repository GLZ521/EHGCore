 /// @file TemplateEnumConstant.h
 /// @brief TemplateEnumConstant 
 /// @createtime 2025-06-09

#ifndef TEMPLATEENUMCONSTANT_H
#define TEMPLATEENUMCONSTANT_H

#include <optional>
// enum template

#define DEFINE_ENUM_WITH_STRINGS(EnumName, ENUM_ITEMS_WITH_ENUM_NAME)            \
    enum class EnumName {                                         \
        ENUM_ITEMS_WITH_ENUM_NAME(DEFINE_ENUM_ITEM)                             \
    };                                                           \
                                                                 \
    inline std::string EnumName##ToString(EnumName v){           \
        switch (v) { \
            ENUM_ITEMS_WITH_ENUM_NAME(DEFINE_ENUM_ITEM_CASE) \
            default:        \
                break ;\
        } ; \
        return "" ;                                      \
    }                                                   \
    inline std::optional<EnumName> EnumName##FromString(const std::string& str) { \
        static const std::unordered_map<std::string, EnumName> map = {            \
            ENUM_ITEMS_WITH_ENUM_NAME(GENERATE_STRING_TO_ENUM_PAIR)                  \
        };                                                                        \
        auto it = map.find(str);                                                  \
        if (it != map.end()) return it->second;                                   \
        return std::nullopt;                                                      \
    }

// 辅助宏
#define DEFINE_ENUM_ITEM_CASE(EnumName, name) case EnumName::name: return #name ;
#define DEFINE_ENUM_ITEM(EnumName,name) name,
#define GENERATE_STRING_TO_ENUM_PAIR(EnumName,name) {#name, EnumName::name},

#endif