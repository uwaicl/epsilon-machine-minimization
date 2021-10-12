#ifndef _MATH_FUNC_H_

#define _MATH_FUNC_H_

inline long long binpow(long long a, int n) {
	if (n == 0) return 1;
	if (n & 1) return binpow(a, n - 1) * a;
	long long b = binpow(a, n / 2);
	return b * b;
}

#endif // !_MATH_FUNC_H_