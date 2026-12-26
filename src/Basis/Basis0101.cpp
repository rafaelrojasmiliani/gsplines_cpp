#include <cmath>
#include <eigen3/Eigen/Core>
#include <gsplines/Basis/Basis0101.hpp>

namespace gsplines::basis {

namespace {
constexpr double kSqrt2Over4 = 0.35355339059327379;

inline double compute_k(double _alpha) {
  return kSqrt2Over4 * std::sqrt(std::sqrt(_alpha / (1.0 - _alpha)));
}
}  // namespace

void compute_Q_block(double _tau, double _alpha,
                     Eigen::Ref<Eigen::MatrixXd> _res);

void compute_Qd1_block(double _tau, double _alpha,
                       Eigen::Ref<Eigen::MatrixXd> _res);
void compute_Qd2_block(double _tau, double _alpha,
                       Eigen::Ref<Eigen::MatrixXd> _res);
void compute_Qd3_block(double _tau, double _alpha,
                       Eigen::Ref<Eigen::MatrixXd> _res);

void compute_Qd1_dtau_block(double _tau, double _alpha,
                            Eigen::Ref<Eigen::MatrixXd> _res);
void compute_Qd3_dtau_block(double _tau, double _alpha,
                            Eigen::Ref<Eigen::MatrixXd> _res);

Basis0101::Basis0101(double _alpha)
    : Basis(6, "basis0101", [_alpha]() {
        Eigen::VectorXd res(1);
        res(0) = _alpha;
        return res;
      }()) {}

std::shared_ptr<Basis0101> Basis0101::get(double k) {
  return std::shared_ptr<Basis0101>(new Basis0101(k));
}

double Basis0101::get_alpha() const { return this->get_parameters()(0); }

void Basis0101::eval_on_window(
    double _s, double _tau,
    Eigen::Ref<Eigen::VectorXd, 0, Eigen::InnerStride<>> _buff) const {
  double alpha = this->get_parameters()(0);
  double k = compute_k(alpha);
  double p = _tau * k * _s;
  double expp = std::exp(p);
  double inv_expp = 1.0 / expp;
  double cosp = std::cos(p);
  double sinp = std::sin(p);
  _buff[0] = expp * cosp;
  _buff[1] = expp * sinp;
  _buff[2] = cosp * inv_expp;
  _buff[3] = sinp * inv_expp;
  _buff[4] = p;
  _buff[5] = 1.0;
}

void Basis0101::eval_derivative_on_window(
    double _s, double _tau, unsigned int _deg,
    Eigen::Ref<Eigen::VectorXd, 0, Eigen::InnerStride<>> _buff) const {
  double alpha = this->get_parameters()(0);
  double k = compute_k(alpha);
  double p = _tau * k * _s;
  double expp = std::exp(p);
  double inv_expp = 1.0 / expp;
  double cosp = std::cos(p);
  double sinp = std::sin(p);
  _buff[0] = expp * cosp;
  _buff[1] = expp * sinp;
  _buff[2] = cosp * inv_expp;
  _buff[3] = sinp * inv_expp;
  _buff[4] = p;
  _buff[5] = 1.0;

  double scale = k * 2.0;
  for (unsigned int i = 1; i <= _deg; i++) {
    double v0 = _buff[0];
    double v1 = _buff[1];
    _buff[0] = (v0 - v1) * scale;
    _buff[1] = (v0 + v1) * scale;
    v0 = _buff[2];
    v1 = _buff[3];
    _buff[2] = (-v0 - v1) * scale;
    _buff[3] = (v0 - v1) * scale;
    _buff[4] = _buff[5] * scale;
    _buff[5] = 0.0;
  }
}

void Basis0101::eval_derivative_wrt_tau_on_window(
    double _s, double _tau, unsigned int _deg,
    Eigen::Ref<Eigen::VectorXd, 0, Eigen::InnerStride<>> _buff) const {
  double alpha = this->get_parameters()(0);
  double k = compute_k(alpha);

  this->eval_derivative_on_window(_s, _tau, _deg, _buff);
  double scale = _s * k;
  double v0 = _buff[0];
  double v1 = _buff[1];
  _buff[0] = (v0 - v1) * scale;
  _buff[1] = (v0 + v1) * scale;
  v0 = _buff[2];
  v1 = _buff[3];
  _buff[2] = (-v0 - v1) * scale;
  _buff[3] = (v0 - v1) * scale;
  _buff[4] = _buff[5] * scale;
  _buff[5] = 0.0;
}

void Basis0101::add_derivative_matrix_deriv_wrt_tau(
    double tau, std::size_t _deg, Eigen::Ref<Eigen::MatrixXd> _mat) {
  double alpha = this->get_parameters()(0);
  switch (_deg) {
    case 1:
      compute_Qd1_dtau_block(tau, alpha, qBuffer_);
      break;
    case 3:
      compute_Qd3_dtau_block(tau, alpha, qBuffer_);
      break;
    default:
      throw std::invalid_argument(
          "For basis 1010 this derivative wrt tau is not implemented");
  }
  _mat.noalias() += qBuffer_;
}

void Basis0101::add_derivative_matrix(double tau, std::size_t _deg,
                                      Eigen::Ref<Eigen::MatrixXd> _mat) {
  double alpha = this->get_parameters()(0);
  switch (_deg) {
    case 0:
      compute_Q_block(tau, alpha, qBuffer_);
      break;
    case 1:
      compute_Qd1_block(tau, alpha, qBuffer_);
      break;
    case 2:
      compute_Qd2_block(tau, alpha, qBuffer_);
      break;
    case 3:
      compute_Qd3_block(tau, alpha, qBuffer_);
      break;
    default:
      throw std::invalid_argument(
          "This derivative matrix has not been implemented");
  }
  _mat.noalias() += qBuffer_;
}

std::unique_ptr<Basis> Basis0101::clone() const {
  return std::unique_ptr<Basis>(new Basis0101(*this));
}
std::unique_ptr<Basis> Basis0101::move_clone() {
  return std::unique_ptr<Basis>(new Basis0101(std::move(*this)));
}

Eigen::MatrixXd Basis0101::derivative_matrix_impl(std::size_t _deg) const {
  static constexpr std::array<double, 36> d1matrix = {
      1, -1, 0, 0,  0, 0, 1, 1, 0, 0, 0, 0, 0, 0, -1, -1, 0, 0,
      0, 0,  1, -1, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0,  0,  0, 0};

  double alpha = this->get_parameters()(0);
  if (_deg == 0) {
    return Eigen::MatrixXd::Identity(6, 6);
  }

  double k = compute_k(alpha);
  double tauk = k * 2.0;

  Eigen::MatrixXd Q(Eigen::Map<const Eigen::MatrixXd>(d1matrix.data(), 6, 6));

  Q *= tauk;

  for (std::size_t i = 2; i <= _deg; i++) {
    Q *= Q;
  }

  return Q;
}

void compute_Qd3_block(double _tau, double _alpha,
                       Eigen::Ref<Eigen::MatrixXd> _res) {
  const double k = compute_k(_alpha);
  const double k2 = k * k;
  const double k4 = k2 * k2;
  const double k5 = k4 * k;
  const double k6 = k5 * k;
  const double tk = _tau * k;
  const double s = std::sin(tk);
  const double c = std::cos(tk);
  const double s2 = s * s;
  const double c2 = c * c;
  const double sc = s * c;
  const double e2 = std::exp(2.0 * tk);
  const double e2_inv = 1.0 / e2;
  const double sinh2 = e2 - e2_inv;
  const double cosh2 = e2 + e2_inv;

  const double k5_32 = 32.0 * k5;
  const double a00 = k5_32 * ((3.0 * s2 + c2) * sinh2 + 2.0 * sc * cosh2);
  const double a01 = k5_32 * ((s2 - c2) * sinh2 - 2.0 * sc * cosh2);
  const double a11 = k5_32 * ((s2 + 3.0 * c2) * sinh2 - 2.0 * sc * cosh2);
  const double a02 = -256.0 * k5 * sc;
  const double a03 = -256.0 * _tau * k6;

  _res.setZero();
  _res(0, 0) = a00;
  _res(0, 1) = a01;
  _res(0, 2) = a02;
  _res(0, 3) = a03;
  _res(1, 0) = a01;
  _res(1, 1) = a11;
  _res(1, 2) = -a03;
  _res(1, 3) = -a02;
  _res(2, 0) = a02;
  _res(2, 1) = -a03;
  _res(2, 2) = a00;
  _res(2, 3) = -a01;
  _res(3, 0) = a03;
  _res(3, 1) = -a02;
  _res(3, 2) = -a01;
  _res(3, 3) = a11;
}

void compute_Qd3_dtau_block(double _tau, double _alpha,
                            Eigen::Ref<Eigen::MatrixXd> _res) {
  const double k = compute_k(_alpha);
  const double k2 = k * k;
  const double k6 = k2 * k2 * k2;
  const double tk = _tau * k;
  const double s = std::sin(tk);
  const double c = std::cos(tk);
  const double s2 = s * s;
  const double c2 = c * c;
  const double sc = s * c;
  const double e2 = std::exp(2.0 * tk);
  const double e2_inv = 1.0 / e2;
  const double sinh2 = e2 - e2_inv;
  const double cosh2 = e2 + e2_inv;

  const double k6_128 = 128.0 * k6;
  const double a00 = k6_128 * (cosh2 + 2.0 * sc * sinh2);
  const double a01 = k6_128 * (s2 - c2) * cosh2;
  const double a11 = k6_128 * (cosh2 - 2.0 * sc * sinh2);
  const double a02 = 256.0 * k6 * (s2 - c2);
  const double a03 = -256.0 * k6;

  _res.setZero();
  _res(0, 0) = a00;
  _res(0, 1) = a01;
  _res(0, 2) = a02;
  _res(0, 3) = a03;
  _res(1, 0) = a01;
  _res(1, 1) = a11;
  _res(1, 2) = -a03;
  _res(1, 3) = -a02;
  _res(2, 0) = a02;
  _res(2, 1) = -a03;
  _res(2, 2) = a00;
  _res(2, 3) = -a01;
  _res(3, 0) = a03;
  _res(3, 1) = -a02;
  _res(3, 2) = -a01;
  _res(3, 3) = a11;
}

void compute_Qd1_block(double _tau, double _alpha,
                       Eigen::Ref<Eigen::MatrixXd> _res) {
  const double k = compute_k(_alpha);
  const double k2 = k * k;
  const double tk = _tau * k;
  const double s = std::sin(tk);
  const double c = std::cos(tk);
  const double s2 = s * s;
  const double c2 = c * c;
  const double sc = s * c;
  const double e = std::exp(tk);
  const double e_inv = 1.0 / e;
  const double e2 = e * e;
  const double e2_inv = e_inv * e_inv;
  const double sinh2 = e2 - e2_inv;
  const double cosh2 = e2 + e2_inv;

  const double hk = 0.5 * k;
  const double a00 = hk * ((s2 + 3.0 * c2) * sinh2 - 2.0 * sc * cosh2);
  const double a01 = hk * ((c2 - s2) * sinh2 + 2.0 * sc * cosh2);
  const double a11 = hk * ((3.0 * s2 + c2) * sinh2 + 2.0 * sc * cosh2);
  const double a02 = -4.0 * k * sc;
  const double a03 = 4.0 * _tau * k2;
  const double a04 = 2.0 * k * (e - e_inv) * c;
  const double a14 = 2.0 * k * (e + e_inv) * s;

  _res.setZero();
  _res(0, 0) = a00;
  _res(0, 1) = a01;
  _res(0, 2) = a02;
  _res(0, 3) = a03;
  _res(0, 4) = a04;
  _res(1, 0) = a01;
  _res(1, 1) = a11;
  _res(1, 2) = -a03;
  _res(1, 3) = -a02;
  _res(1, 4) = a14;
  _res(2, 0) = a02;
  _res(2, 1) = -a03;
  _res(2, 2) = a00;
  _res(2, 3) = -a01;
  _res(2, 4) = -a04;
  _res(3, 0) = a03;
  _res(3, 1) = -a02;
  _res(3, 2) = -a01;
  _res(3, 3) = a11;
  _res(3, 4) = a14;
  _res(4, 0) = a04;
  _res(4, 1) = a14;
  _res(4, 2) = -a04;
  _res(4, 3) = a14;
  _res(4, 4) = a03;
}

void compute_Qd1_dtau_block(double _tau, double _alpha,
                            Eigen::Ref<Eigen::MatrixXd> _res) {
  const double k = compute_k(_alpha);
  const double k2 = k * k;
  const double tk = _tau * k;
  const double s = std::sin(tk);
  const double c = std::cos(tk);
  const double s2 = s * s;
  const double c2 = c * c;
  const double sc = s * c;
  const double e = std::exp(tk);
  const double e_inv = 1.0 / e;
  const double sinh1 = e - e_inv;
  const double cosh1 = e + e_inv;
  const double e2 = e * e;
  const double e2_inv = e_inv * e_inv;
  const double sinh2 = e2 - e2_inv;
  const double cosh2 = e2 + e2_inv;

  const double k2_2 = 2.0 * k2;
  const double a00 = k2_2 * (cosh2 - 2.0 * sc * sinh2);
  const double a01 = k2_2 * (c2 - s2) * cosh2;
  const double a11 = k2_2 * (cosh2 + 2.0 * sc * sinh2);
  const double a02 = 4.0 * k2 * (s2 - c2);
  const double a03 = 4.0 * k2;
  const double a04 = k2_2 * (c * cosh1 - s * sinh1);
  const double a14 = k2_2 * (c * cosh1 + s * sinh1);

  _res.setZero();
  _res(0, 0) = a00;
  _res(0, 1) = a01;
  _res(0, 2) = a02;
  _res(0, 3) = a03;
  _res(0, 4) = a04;
  _res(1, 0) = a01;
  _res(1, 1) = a11;
  _res(1, 2) = -a03;
  _res(1, 3) = -a02;
  _res(1, 4) = a14;
  _res(2, 0) = a02;
  _res(2, 1) = -a03;
  _res(2, 2) = a00;
  _res(2, 3) = -a01;
  _res(2, 4) = -a04;
  _res(3, 0) = a03;
  _res(3, 1) = -a02;
  _res(3, 2) = -a01;
  _res(3, 3) = a11;
  _res(3, 4) = a14;
  _res(4, 0) = a04;
  _res(4, 1) = a14;
  _res(4, 2) = -a04;
  _res(4, 3) = a14;
  _res(4, 4) = a03;
}

void compute_Qd2_block(double _tau, double _alpha,
                       Eigen::Ref<Eigen::MatrixXd> _res) {
  const double k = compute_k(_alpha);
  const double tk = _tau * k;
  const double t2k3 = _tau * _tau * k * k * k;
  const double t3k4 = t2k3 * tk;
  const double s = std::sin(tk);
  const double c = std::cos(tk);
  const double s2 = s * s;
  const double c2 = c * c;
  const double sc = s * c;
  const double e2 = std::exp(2.0 * tk);
  const double e2_inv = 1.0 / e2;
  const double sinh2 = e2 - e2_inv;
  const double cosh2 = e2 + e2_inv;

  const double a00 = t2k3 * ((3.0 * s2 + c2) * sinh2 - 2.0 * sc * cosh2);
  const double a01 = t2k3 * ((c2 - s2) * sinh2 - 2.0 * sc * cosh2);
  const double a11 = t2k3 * ((s2 + 3.0 * c2) * sinh2 + 2.0 * sc * cosh2);
  const double a02 = -8.0 * t3k4 + 8.0 * t2k3 * sc;
  const double a13 = -8.0 * t3k4 - 8.0 * t2k3 * sc;

  _res.setZero();
  _res(0, 0) = a00;
  _res(0, 1) = a01;
  _res(0, 2) = a02;
  _res(1, 0) = a01;
  _res(1, 1) = a11;
  _res(1, 3) = a13;
  _res(2, 0) = a02;
  _res(2, 2) = a00;
  _res(2, 3) = -a01;
  _res(3, 1) = a13;
  _res(3, 2) = -a01;
  _res(3, 3) = a11;
}

void compute_Q_block(double _tau, double _alpha,
                     Eigen::Ref<Eigen::MatrixXd> _res) {
  const double k = compute_k(_alpha);
  const double inv_k = 1.0 / k;
  const double tk = _tau * k;
  const double s = std::sin(tk);
  const double c = std::cos(tk);
  const double s2 = s * s;
  const double c2 = c * c;
  const double sc = s * c;
  const double e = std::exp(tk);
  const double e_inv = 1.0 / e;
  const double sinh1 = e - e_inv;
  const double cosh1 = e + e_inv;
  const double e2 = e * e;
  const double e2_inv = e_inv * e_inv;
  const double sinh2 = e2 - e2_inv;
  const double cosh2 = e2 + e2_inv;

  const double c00625 = 0.0625 * inv_k;
  const double a00 = c00625 * ((s2 + 3.0 * c2) * sinh2 + 2.0 * sc * cosh2);
  const double a01 = c00625 * ((s2 - c2) * sinh2 + 2.0 * sc * cosh2);
  const double a11 = c00625 * ((3.0 * s2 + c2) * sinh2 - 2.0 * sc * cosh2);
  const double half_sc_k = 0.5 * sc * inv_k;
  const double a02 = 0.5 * _tau + half_sc_k;
  const double a13 = 0.5 * _tau - half_sc_k;
  const double a04 =
      0.25 * (_tau * (s * sinh1 + c * cosh1) - inv_k * s * cosh1);
  const double a14 =
      0.25 * (_tau * (s * sinh1 - c * cosh1) + inv_k * c * sinh1);
  const double a05 = 0.25 * inv_k * (s * cosh1 + c * sinh1);
  const double a15 = 0.25 * inv_k * (s * cosh1 - c * sinh1);

  _res.setZero();
  _res(0, 0) = a00;
  _res(0, 1) = a01;
  _res(0, 2) = a02;
  _res(0, 4) = a04;
  _res(0, 5) = a05;
  _res(1, 0) = a01;
  _res(1, 1) = a11;
  _res(1, 3) = a13;
  _res(1, 4) = a14;
  _res(1, 5) = a15;
  _res(2, 0) = a02;
  _res(2, 2) = a00;
  _res(2, 3) = -a01;
  _res(2, 4) = -a04;
  _res(2, 5) = a05;
  _res(3, 1) = a13;
  _res(3, 2) = -a01;
  _res(3, 3) = a11;
  _res(3, 4) = a14;
  _res(3, 5) = -a15;
  _res(4, 0) = a04;
  _res(4, 1) = a14;
  _res(4, 2) = -a04;
  _res(4, 3) = a14;
  _res(4, 4) = (1.0 / 3.0) * (_tau * _tau * _tau) * (k * k);
  _res(5, 0) = a05;
  _res(5, 1) = a15;
  _res(5, 2) = a05;
  _res(5, 3) = -a15;
  _res(5, 5) = _tau;
}

}  // namespace gsplines::basis
