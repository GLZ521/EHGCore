/* ===================================================================
 * Copyright (C) 2024 Hefei Jiushao Intelligent Technology Co., Ltd.
 * All rights reserved.
 *
 * This software is licensed under the GNU Affero General Public License
 * v3.0 (AGPLv3.0) or a commercial license. You may choose to use this
 * software under the terms of either license.
 *
 * For more information about the AGPLv3.0 license, please visit:
 * https://www.gnu.org/licenses/agpl-3.0.html
 * For licensing inquiries or to obtain a commercial license, please
 * contact Hefei Jiushao Intelligent Technology Co., Ltd.
 * ===================================================================
 * Author: JasonChen
 */
#include <string>
#ifndef CONSTANT_H
#define CONSTANT_H

#define DEFAULT_NAMESPACE FlexMatrix::Earth::Core
#define DEFAULT_NAMESPACE_BEGIN \
    namespace DEFAULT_NAMESPACE \
    {

#define DEFAULT_NAMESPACE_END \
    }                       \
    ;

#define ADD_FIELD_DEFAULT_WITH_CONST_GETTER(type,Name) \
    public: \
        type const &  Get##Name() const { return Name##_; } \
        void Set##Name(type Name) { Name##_ = Name; } \
    protected: \
        type Name##_ ;

#endif // CONSTANT_H