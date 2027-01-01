/**
 * @file Stats.cpp
 * @brief Implementation of Stats.
 */
#include <string>
#include <vector>
#include <cmath>
#include <cassert>
#include <string>
#include <vector>
#include <map>
#include <iostream>

#include "Stats.h"

using namespace std;

/**
 * @brief Vec mean.
 *
 * @param data_vec Description.
 *
 * @return Description.
 */
double vec_mean(const vector<double> &data_vec)
{
	RunningStats stats;
	stats.add(data_vec);
	return stats.comp_mean();
}

/**
 * @brief Vec mean missing data.
 *
 * @param data_vec Description.
 * @param missing_val Description.
 *
 * @return Description.
 */
double vec_mean_missing_data(const vector<double> &data_vec, double missing_val)
{
	RunningStatsMissingData stats(missing_val);
	stats.add(data_vec);
	return stats.comp_mean();
}

/**
 * @brief Vec array prod.
 *
 * @param data_vec1 Description.
 * @param data_vec2 Description.
 * @param missing_val Description.
 *
 * @return Description.
 */
vector<double> vec_array_prod(const vector<double> &data_vec1, const vector<double> &data_vec2, double missing_val)
{
	vector<double> prod_vec = data_vec1;
	assert(data_vec1.size() == data_vec2.size());

	size_t len = data_vec1.size();

	for (size_t i = 0; i < len; ++i)
	{
		if (data_vec1[i] == missing_val || data_vec1[2] == missing_val)
		{
			prod_vec[i] = missing_val;
		}
		else
		{
			prod_vec[i] = data_vec1[i] * data_vec2[i];
		}
	}
	return prod_vec;
}

/**
 * @brief Sum of prod missing data.
 *
 * @param x_vec Description.
 * @param y_vec Description.
 * @param missing_val Description.
 *
 * @return Description.
 */
pair<double, size_t> sum_of_prod_missing_data(const std::vector<double> &x_vec, const std::vector<double> &y_vec, double missing_val)
{
	double m_xy_k = 0;
	double x_k, y_k, xy_k;

	assert(x_vec.size() == y_vec.size());
	size_t n = x_vec.size();
	size_t n_actual = 0;

	int k;
	//compute the mean value of the product of x and y
	for (k = 1; k <= n; ++k)
	{
		x_k = x_vec[k - 1];
		y_k = y_vec[k - 1];
		if (x_k != missing_val && y_k != missing_val)
		{
			xy_k = x_k * y_k;
			m_xy_k = xy_k;
			++n_actual;
			break;
		}
	}
	for (k += 1; k <= n; ++k)
	{
		x_k = x_vec[k - 1];
		y_k = y_vec[k - 1];

		if (x_k != missing_val && y_k != missing_val)
		{
			xy_k = x_k * y_k;
			// a running mean over the values used so far, not over the position in the vector
			++n_actual;
			m_xy_k += (xy_k - m_xy_k) / n_actual;
		}
	}
	// m_xy_k is the mean of x * y
	return make_pair(m_xy_k * n_actual, n_actual);
}

/**
 * @brief Sobol u missing data.
 *
 * @param x_vec Description.
 * @param y_vec Description.
 * @param missing_val Description.
 *
 * @return Description.
 */
double sobol_u_missing_data(const std::vector<double> &x_vec, const std::vector<double> &y_vec, double missing_val)
{
	pair<double, size_t> data = sum_of_prod_missing_data(x_vec, y_vec, missing_val);
	double u = data.first / (data.second - 1.0);
	return u;
}

/**
 * @brief Si saltelli numer.
 *
 * @param y_a Description.
 * @param y_b Description.
 * @param y_c Description.
 * @param missing_val Description.
 *
 * @return Description.
 */
double si_saltelli_numer(const std::vector<double>& y_a, const std::vector<double>& y_b, const std::vector<double>& y_c, double missing_val)
{
	assert (y_a.size() == y_b.size());
	assert (y_a.size() == y_c.size());
	int valid_count = 0;
	double a, b, c;
	double t = 0;
	for (int i = 0; i < y_a.size(); i++)
	{
		a = y_a[i], b = y_b[i], c = y_c[i];
		if ((a == missing_val) ||
			(b == missing_val) ||
			(c == missing_val))
			continue;
		valid_count++;
		t = t + (b * (c - a));

	}
	t = t / valid_count;

	return t;

}


/**
 * @brief Sti saltelli numer.
 *
 * @param y_a Description.
 * @param y_c Description.
 * @param missing_val Description.
 *
 * @return Description.
 */
double sti_saltelli_numer(const std::vector<double>& y_a, const std::vector<double>& y_c, double missing_val)
{
	assert(y_a.size() == y_c.size());
	int valid_count = 0;
	double a, b, c;
	double t = 0;
	for (int i = 0; i < y_a.size(); i++)
	{
		a = y_a[i], c = y_c[i];
		if ((a == missing_val) ||
			(c == missing_val))
			continue;
		valid_count++;
		t = t + pow((a - c), 2);

	}
	t = t / (2.0 * valid_count);
	return t;
}

/**
 * @brief Reset.
 */
void RunningStats::reset()
{
	n = 0;
	mk = 0.0;
	mk_abs = 0.0;
	qk = 0.0;
}

/**
 * @brief Add.
 *
 * @param sample Description.
 */
void RunningStats::add(double sample)
{
	++n;
	if (n==1)
	{
		mk = sample;
		mk_abs = abs(sample);
		qk = 0.0;
	}
	else
	{
		qk += (n - 1) * pow((sample - mk), 2.0) / n; // must happen before mk is updated
		mk += (sample - mk) / n;
		mk_abs += (abs(sample) - mk_abs) / n;
	}
}

/**
 * @brief Add.
 *
 * @param sample Description.
 */
void RunningStats::add(const std::vector<double> &sample)
{
	for (auto &s : sample)
	{
	   add(s);
	}
}

/**
 * @brief Comp var.
 *
 * @return Description.
 */
double RunningStats::comp_var() const
{
	return qk / (n-1);
}

/**
 * @brief Comp sigma.
 *
 * @return Description.
 */
double RunningStats::comp_sigma() const
{
	return sqrt(comp_var());
}

/**
 * @brief Comp mean.
 *
 * @return Description.
 */
double RunningStats::comp_mean() const
{
return mk;
}

/**
 * @brief Comp abs mean.
 *
 * @return Description.
 */
double RunningStats::comp_abs_mean() const
{
	return mk_abs;
}

/**
 * @brief Comp nsamples.
 *
 * @return Description.
 */
long RunningStats::comp_nsamples() const
{
	return n;
}

/**
 * @brief Add.
 *
 * @param sample Description.
 */
void RunningStatsMissingData::add(double sample)
{
	if (sample != missing_value)
	{
		RunningStats::add(sample);
	}
}

/**
 * @brief Add.
 *
 * @param sample Description.
 */
void RunningStatsMissingData::add(const std::vector<double> &sample)
{
	for (auto &s : sample)
	{
		add(s);
	}
}
