#pragma once
#include <cstdint>
#include <type_traits>
#include <string>
#include <vector>
#include <iostream>
#include <stdexcept>
#if __has_include(<gmp.h>)
#include <gmp.h>
using local_mpz_struct=__mpz_struct;
#elif defined(HUR_ALLOW_GMP_ABI_FALLBACK)
extern "C" {
typedef struct { int _mp_alloc; int _mp_size; unsigned long *_mp_d; } local_mpz_struct;
void __gmpz_init(local_mpz_struct*);
void __gmpz_clear(local_mpz_struct*);
void __gmpz_init_set(local_mpz_struct*,const local_mpz_struct*);
void __gmpz_set_ui(local_mpz_struct*,unsigned long);
int __gmpz_set_str(local_mpz_struct*,const char*,int);
char* __gmpz_get_str(char*,int,const local_mpz_struct*);
unsigned long __gmpz_get_ui(const local_mpz_struct*);
long __gmpz_get_si(const local_mpz_struct*);
size_t __gmpz_sizeinbase(const local_mpz_struct*,int);
void __gmpz_swap(local_mpz_struct*,local_mpz_struct*);
void __gmpz_add(local_mpz_struct*,const local_mpz_struct*,const local_mpz_struct*);
void __gmpz_sub(local_mpz_struct*,const local_mpz_struct*,const local_mpz_struct*);
void __gmpz_mul(local_mpz_struct*,const local_mpz_struct*,const local_mpz_struct*);
void __gmpz_addmul(local_mpz_struct*,const local_mpz_struct*,const local_mpz_struct*);
void __gmpz_addmul_ui(local_mpz_struct*,const local_mpz_struct*,unsigned long);
void __gmpz_submul_ui(local_mpz_struct*,const local_mpz_struct*,unsigned long);
void __gmpz_tdiv_q(local_mpz_struct*,const local_mpz_struct*,const local_mpz_struct*);
void __gmpz_tdiv_r(local_mpz_struct*,const local_mpz_struct*,const local_mpz_struct*);
void __gmpz_neg(local_mpz_struct*,const local_mpz_struct*);
void __gmpz_mul_2exp(local_mpz_struct*,const local_mpz_struct*,unsigned long);
int __gmpz_cmp(const local_mpz_struct*,const local_mpz_struct*);
}
#define mpz_init __gmpz_init
#define mpz_clear __gmpz_clear
#define mpz_init_set __gmpz_init_set
#define mpz_set_ui __gmpz_set_ui
#define mpz_set_str __gmpz_set_str
#define mpz_get_str __gmpz_get_str
#define mpz_get_ui __gmpz_get_ui
#define mpz_get_si __gmpz_get_si
#define mpz_sizeinbase __gmpz_sizeinbase
#define mpz_swap __gmpz_swap
#define mpz_add __gmpz_add
#define mpz_sub __gmpz_sub
#define mpz_mul __gmpz_mul
#define mpz_addmul __gmpz_addmul
#define mpz_addmul_ui __gmpz_addmul_ui
#define mpz_submul_ui __gmpz_submul_ui
#define mpz_tdiv_q __gmpz_tdiv_q
#define mpz_tdiv_r __gmpz_tdiv_r
#define mpz_neg __gmpz_neg
#define mpz_mul_2exp __gmpz_mul_2exp
#define mpz_cmp __gmpz_cmp
#else
#error "GMP headers missing. On macOS install with: brew install gmp"
#endif

class cpp_int {
 local_mpz_struct v;
public:
 std::string str()const{std::vector<char>b(mpz_sizeinbase(&v,10)+3);mpz_get_str(b.data(),10,&v);return b.data();}
 void set_string(const std::string&s){if(mpz_set_str(&v,s.c_str(),10))throw std::runtime_error("invalid integer in checkpoint");}
 cpp_int(){mpz_init(&v);}
 template<class T,typename std::enable_if<std::is_integral<T>::value,int>::type=0>
 cpp_int(T n){mpz_init(&v);if constexpr(std::is_signed<T>::value){
  if(n<0){mpz_set_ui(&v,static_cast<unsigned long>(-(n+1))+1);mpz_neg(&v,&v);}
  else mpz_set_ui(&v,static_cast<unsigned long>(n));
 }else mpz_set_ui(&v,static_cast<unsigned long>(n));}
 cpp_int(const cpp_int&b){mpz_init_set(&v,&b.v);}
 cpp_int(cpp_int&&b)noexcept{mpz_init(&v);mpz_swap(&v,&b.v);}
 ~cpp_int(){mpz_clear(&v);}
 cpp_int&operator=(cpp_int b){mpz_swap(&v,&b.v);return *this;}
 template<class T>T convert_to()const{if constexpr(std::is_signed<T>::value)return static_cast<T>(mpz_get_si(&v));else return static_cast<T>(mpz_get_ui(&v));}
 explicit operator bool()const{return v._mp_size!=0;}
 unsigned bit_index()const{return mpz_sizeinbase(&v,2)-1;}
 size_t allocated_bytes()const{return size_t(v._mp_alloc)*sizeof(unsigned long);}
 friend cpp_int operator+(const cpp_int&a,const cpp_int&b){cpp_int c;mpz_add(&c.v,&a.v,&b.v);return c;}
 friend cpp_int operator-(const cpp_int&a,const cpp_int&b){cpp_int c;mpz_sub(&c.v,&a.v,&b.v);return c;}
 friend cpp_int operator*(const cpp_int&a,const cpp_int&b){cpp_int c;mpz_mul(&c.v,&a.v,&b.v);return c;}
 friend cpp_int operator/(const cpp_int&a,const cpp_int&b){cpp_int c;mpz_tdiv_q(&c.v,&a.v,&b.v);return c;}
 friend cpp_int operator%(const cpp_int&a,const cpp_int&b){cpp_int c;mpz_tdiv_r(&c.v,&a.v,&b.v);return c;}
 friend cpp_int operator-(const cpp_int&a){cpp_int c;mpz_neg(&c.v,&a.v);return c;}
 friend cpp_int operator<<(const cpp_int&a,unsigned b){cpp_int c;mpz_mul_2exp(&c.v,&a.v,b);return c;}
 cpp_int&operator+=(const cpp_int&b){mpz_add(&v,&v,&b.v);return *this;}
 cpp_int&operator-=(const cpp_int&b){mpz_sub(&v,&v,&b.v);return *this;}
 cpp_int&operator*=(const cpp_int&b){mpz_mul(&v,&v,&b.v);return *this;}
 cpp_int&operator/=(const cpp_int&b){mpz_tdiv_q(&v,&v,&b.v);return *this;}
 void addmul(const cpp_int&b,int32_t c){if(c>=0)mpz_addmul_ui(&v,&b.v,c);else mpz_submul_ui(&v,&b.v,uint32_t(-int64_t(c)));}
 void addmul(const cpp_int&a,const cpp_int&b){mpz_addmul(&v,&a.v,&b.v);}
 void addmul_i64(const cpp_int&b,int64_t c){if(c>=0)mpz_addmul_ui(&v,&b.v,uint64_t(c));else mpz_submul_ui(&v,&b.v,uint64_t(-(c+1))+1);}
 friend bool operator==(const cpp_int&a,const cpp_int&b){return mpz_cmp(&a.v,&b.v)==0;}
 friend bool operator!=(const cpp_int&a,const cpp_int&b){return !(a==b);}
 friend bool operator<(const cpp_int&a,const cpp_int&b){return mpz_cmp(&a.v,&b.v)<0;}
 friend bool operator>(const cpp_int&a,const cpp_int&b){return b<a;}
 friend bool operator<=(const cpp_int&a,const cpp_int&b){return !(b<a);}
 friend bool operator>=(const cpp_int&a,const cpp_int&b){return !(a<b);}
 friend std::ostream&operator<<(std::ostream&o,const cpp_int&a){std::vector<char>s(mpz_sizeinbase(&a.v,10)+3);mpz_get_str(s.data(),10,&a.v);return o<<s.data();}
 friend std::istream&operator>>(std::istream&i,cpp_int&a){std::string s;i>>s;if(i&&mpz_set_str(&a.v,s.c_str(),10))i.setstate(std::ios::failbit);return i;}
};
