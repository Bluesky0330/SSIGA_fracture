#ifndef _FUNC
#define _FUNC

#include <vector>
#include <string>
#include <mkl.h>
#include "_class.hpp"

using namespace std;

// option file
void Get_Option(const char *s, vector<string> &opt_files);
// memory allocation
void Allocation(const int num, information *info);
void Global_var(const int num, information *info);
// Get input file data
bool is_SSIGA(const information *info);
void Get_Input_1(int tm, const char *filename, information *info);
void Get_Input_2(int tm, const char *filename, information *info);
void Make_INC(information *info);
void Make_INC_for_local_geometric(information *info);
#if 0
// Distributed Load
void Setting_Dist_Load_2D(int mesh_n, int iPatch, int iCoord, double val_Coord, double *Range_Coord, int type_load, double *Coeff_Dist_Load, information *info);
void Setting_Dist_Load_3D(int mesh_n, int iPatch, int iCoord, int jCoord, double val_Coord, double *iRange_Coord, double *jRange_Coord, int type_load, double *iCoeff_Dist_Load, double *jCoeff_Dist_Load, information *info);
int SearchForElement_2D(int mesh_n, int iPatch, int iX, int iY, information *info);
int SearchForElement_3D(int mesh_n, int iPatch, int iX, int iY, int iZ, information *info);
#endif
void setDistLoad(int current_mesh, int patch, int coord, double target_knot, double *range, int type_load, double *dist_load_coeff, information *info);
void setDistLoad(int current_mesh, int patch, int coord_i, int coord_j, double target_knot, double *range_i, double *range_j, int type_load, double *dist_load_coeff_i, double *dist_load_coeff_j, information *info);
// search element
int ele_check(int patch_n, double *para_coord, information *info);
void tilde_coord(double *xi_tilde, double *xi, int patch_num, int ele_num, information *info);
void geo_tilde_coord(double *xi_tilde, double *xi, int patch_num, int ele_num, information *info);
int geo_ele_check(int patch_n, double *para_coord, information *info);
void trans_ele_patch_coord(double *xi_patch, const double *xi_elem, int patch_num, int ele_num, information *info);
void geo_trans_ele_patch_coord(double *xi_patch, const double *xi_elem, int patch_num, int ele_num, information *info);
int trans_local_para_to_local_geo_para(int ele_disp, double *para_disp, double *para_geo, information* info);
int trans_local_para_to_global_para(int ele_loc, double *para_loc, double *para_glo, information* info);
void sort(int total, int *element_n_point);
// gauss points
void Make_gauss_array(information *info);
void Gauss_point(information *info, int temp_GP_1D, double *w_ptr, double *point_ptr, double *w_1D_ptr, double *point_1D_ptr);
void Make_Gauss_points(bool isSinglePatch, information *info);
void prepare_overlay_quadrature(information *info);
void gp_switch(bool flag, information *info);
// K matrix
void Make_D_Matrix(information *info);
void Make_Index_Dof(information *info);
void Make_K_Whole_Ptr_Col(information *info, int mode_select);
void Make_K_Whole_Val(information *info);
void Make_K_Whole_Val_octree(information *info);
void Make_K_EL(int El_No, double *K_EL, information *info);
void Make_coupled_K_EL_locbase(int El_No_loc, int El_No_glo, double *coupled_K_EL, information *info);
void Make_coupled_K_EL_octree_locbase(subcell &subcell_loc, int El_No_glo, double *coupled_K_EL, information *info);
void Make_coupled_K_EL_globase(int El_No_loc, int El_No_glo, double *coupled_K_EL, information *info);
double Make_B_Matrix_anypoint(int El_No, double *B, double *Local_coord, information *info);
double Make_B_Matrix_anypoint_for_SSIGA(int El_No, double *B, double *Local_coord, information *info);
double Make_octree_B_Matrix_anypoint(double one_over_sub_1D,int El_No, double *B, double *Local_coord, information *info);
void BDBJ(int KIEL_SIZE, double *B, double J, double *K_EL, information *info);
void coupled_BDBJ(int KIEL_SIZE_glo, int KIEL_SIZE_loc, double *B, double *BG, double J, double *K_EL, information *info);
double Make_Jac_anypoint(int El_No, double *Local_coord, information *info);
// F vector
void Make_F_Vec(information *info);
void Make_F_Vec_disp_const(information *info);
void Add_Equivalent_Nodal_Force_to_F_Vec(information *info);
// PCG solver
void PCG_Solver(int max_itetarion, double eps, information *info);
void Make_M(int M_mode, double *M, int *M_Ptr, int *M_Col, double *M_diag, int ndof, information *info);
void CG(const int &ndof, double *solution_vec, double *M, int *M_Ptr, int *M_Col, double *M_diag, double *right_vec, double *gg, double *dd, double *pp, double *temp_r);
void M_mat_vec_crs(double *M, int *M_Ptr, int *M_Col, double *vec_result, double *vec, const int &ndof);
double inner_product(int ndof, double *vec1, double *vec2);
int RowCol_to_icount(int row, int col, information *info);
// GMRES solver
void GMRES(int length, double eps, information *info);
// Gaussian Elimination
void GaussianElimination(double *sol, double *r, double *A, int size);
bool GaussianElimination2(double *sol, const double *diff, double *J, int dimension);
void swap_matrix(double *A, double *r, int row1, int row2, int size, double *r_for_swap);
// LU decomposition
void LU(double *sol, double *r, double *A, int size);
void intel_PARDISO(double *sol, double *rhs, int size, information *info);
void intel_PARDISO_for_post_L2_projection(vector<int> &ptr, vector<int> &col, vector<double> &val, double *sol, double *rhs, int size, information *info);
void Inactivate_fictitious_dofs(information *info, MKL_INT &n, MKL_INT &nnz, vector<MKL_INT> &ia, vector<MKL_INT> &ja, vector<double> &a, double *r);
void Inactivate_fictitious_dofs_post(information *info, double *sol, int size);
void sparseLU_update_CP(double *sol, double *r, double *M, int row_n, int col_n);
void intel_PARDISO_for_L2(const int patch, const int size, information *info, information *dec_order);
void intel_PARDISO_for_L2_shape_update(vector<double> &M, vector<int> &M_ptr, vector<int> &M_col, vector<vector<double>> &G, vector<vector<double>> &sol, const int size);
void analyze_pardiso_matrix_svd_and_condition(int size, information *info);
void analyze_pardiso_matrix_svd_and_condition(int size, MKL_INT *ia, MKL_INT *ja, double *a);
void temp_solver(double *sol, double *r, double *M, int row_n, int col_n);
void overdetermined_system(double *sol,double *rhs, double *A, int m, int n);

// Nonlinear
void NL_loop(information *info, char *option_file, char *global_file);

void Allocation_init_NL(information *info);
void Update_FR(information *info, double load_factor);
void Update_increment_field(information *info);
void Init_increment_field(information *info);
void get_load_surface(information *info);
void get_blending_data(information *info);
void Load_disp_curve(information *info, int step);
void Update_previous_external_force(information *info);
void solve_tree(std::shared_ptr<LoadStepNode> node, information *info, double min_size);
bool Newton_Raphson(int step, double factor, double delta_factor, information *info);
bool Convergence(vector<bool> &ep_flag, vector<bool> &ep_flag_aux, bool &aux_flag, information *info, int itr, int *stop, int step, double factor, double delta_factor);
void Calc_K(information *info);
void Calc_K_linear_EL(int El_No, double *K_EL, information *info);
void Calc_K_linear_EL_conditional_for_glo(bool isLocal, int El_No_glo, int El_No_loc, double *K_EL, information *info);
void Calc_K_linear_EL_conditional_for_loc(bool isGlobal, int El_No_loc, int El_No_glo, double *K_EL, information *info);
void Calc_coupled_K_linear_EL(int El_No_loc, int El_No_glo, double *coupled_K_EL, information *info);
void Calc_coupled_K_linear_EL_conditional(int El_No_loc, int El_No_glo, double *coupled_K_EL, information *info);
void Calc_K_nonlinear_EL(int El_No, double *K_EL, information *info);
void Calc_K_nonlinear_EL_conditional_for_glo(bool isLocal, int El_No_glo, int El_No_loc, double *K_EL, information *info);
void Calc_K_nonlinear_EL_conditional_for_loc(bool isGlobal, int El_No_loc, int El_No_glo, double *K_EL, information *info);
void Calc_coupled_K_nonlinear_EL(int El_No_loc, int El_No_glo, double *coupled_K_EL, information *info);
void Calc_coupled_K_nonlinear_EL_conditional(int El_No_loc, int El_No_glo, double *coupled_K_EL, information *info);
void generate_S_matrix(double *Sigma, const double *current_stress);
void BDBJ_NL(int KIEL_SIZE, double *B, double *D, double J, double *K_EL);
void coupled_BDBJ_NL(int KIEL_SIZE_glo, int KIEL_SIZE_loc, double *B, double *BG, double *D, double J, double *K_EL);
void Update_disp_increment(double delta_factor, information *info);

// Make B
double Make_B_component_small_strain(int ele, double *para, double *out_B_component, information *info);
double Make_B_component_small_strain_for_SSIGA(int ele, double *para, double *out_B_component, information *info);
double Make_B_component(int ele, double *para, bool isOverlay, int opp_ele, double *opp_para, double *out_B_component, information *info);
double Make_B_component(int ele, double *para, bool isOverlay, int opp_ele, double *opp_para, double *out_B_component, vector<double> &R, vector<double> &dR, information *info);
double Make_a_q(int ele, double *para, double *a_inv_T, information *info, int crack_dir, double delta, bool coef_flag);
void Make_a(int ele, double *para, double *a, information *info);
void Make_a_tilde_prime(int ele, double *para, double *a, information *info, int crack_dir, double delta);
void Make_a_tilde_prime_for_SSIGA(int ele_disp, double *para_disp, double *a, information *info, int crack_dir, double delta);
void Make_a_tilde_prime_dispatch(int e, bool islocal, double *para, double *a, information *info, int crack_dir, double delta);
void calc_coord_from_tilde_para(int e, bool islocal, vector<double> &para, vector<double> &coord, information *info);
void calc_front_tangent(int e, bool islocal, vector<double> &para, vector<double> &tangent, int crack_dir, information *info);
double Make_updated_jacobian(int ele, double *para, bool isOverlay, int opp_ele, double *opp_para, information *info);
double Make_B_L_NL(int ele, double *para, bool isOverlay, int opp_ele, double *opp_para, double *out_BL, double *out_BNL, information *info);
double Make_B_Linear(int ele, double *para, bool isOverlay, int opp_ele, double *opp_para, double *out_BL, information *info);
double Make_B_Nonlinear(int ele, double *para, bool isOverlay, int opp_ele, double *opp_para, double *out_BNL, information *info);
double Make_B_Linear_small_strain(int ele, double *para, double *out_BL, information *info);
double Make_B_Nonlinear_small_strain(int ele, double *para, double *out_BNL, information *info);

// Internal Force
void Update_internal_force(vector<bool> &ep_flag, information *info);
#if 0
void Update_internal_force_interpolate(information *info, information *aux);
#endif
void Update_internal_force_linear(vector<bool> &ep_flag, information *info);
// External Force
void Update_external_force(information *info);
// Force vector
void Update_force_vector(information *info, double factor, const int itr);

// Stress
double calc_equivalent_stress(double *stress);
double calc_equivalent_plastic_strain_increment(const double relative_equivalent_stress_trial, const double equivalent_plastic_strain, const double yield_stress, information *info);
void get_material(information *info);
double get_hardening_stress(const double equivalent_plastic_strain, information *info);
double get_hardening_modulus(const double equivalent_plastic_strain, information *info);
// D matrix
void D_elastic_smart(double *D_e, information *info);
double D_elastic_dil_coef();
void D_elastic(double *D_e, information *info);
void D_dil(double *D_dil, information *info);
void D_elastoplastic(double *D_ep, const double equivalent_plastic_strain, const double equivalent_plastic_strain_increment, const int ele, const int gauss_point, information *info);
void Modify_D_matrix(double *D, double *current_stress, double *elastic_strain_trial, double *current_deformation_gradients);
int voigtIndex(const int i, const int j);
void convertSymmetric4thOrderMatrixToTensor(double *tensor, double *matrix);
void convertSymmetric4thOrderTensorToMatrix(double *matrix, double *tensor);

// blending function
void get_blending_data(information *info);
void read_auxiliary_mesh(information *info, const char *option_file, const char *global_file);
void get_auxiliary(information *info, char *option_file, char *global_file);
void setBlendingArea(information *info);
double blendingFunction(const int e, const int p, double *para, information *info);
#if 0
double normalizedShapeFunction(int patch, int dim, double blending_range, double *blending_range_array, double knot, int face, information *info);
#endif
double cosFunction(double blending_range, double *blending_range_array, double knot, int face);
double cubicFunction(double blending_range, double *blending_range_array, double knot, int face);
double linearFunction(double blending_range, double *blending_range_array, double knot, int face);
void findEllipseIntersection(vector<double> &result, const vector<double> &o, const vector<double> &r, const vector<double> &a, const int dim);
void findAxisIntersection(vector<double> &result, const vector<double> &o, const vector<double> &a, const int dim);
void debugBlendingFunctionGlo(information *info, int itr);
void debugBlendingFunctionLoc(information *info, int itr);
void debugBlendingFunctionAux(information *info, int itr);
template <typename T>
void swapEndian(T &val);
bool fictitiousAreaCheck(int e, int p, double *para, information *info);
// Inactive fictitious dofs
void Inactivate_fictitious_dofs_pre(information *info);
// B-bar method using L2 projection
void get_decreased_order_data(information *info, char *option_file);
int L2_M_RowCol_to_icount(int &p, int &row, int &col, information *dec_order);
int L2_debug_RowCol_to_icount(vector<int> &M_ptr_debug, vector<int> &M_col_debug, int &row, int &col);
// Update Control Point
int Update_Control_Point_glo(information *info);
int Update_Control_Point_loc(information *info);
int Update_Control_Point_glo_old(information *info);
int Update_Control_Point_loc_old(information *info);
void Update_Control_Point_substitute_glo_aux(information *info, information *aux);
int Update_Control_Point_aux_old(information *info);
// L2 projection
void Update_Control_Point_glo_using_L2_projection(information *info);
void Update_Control_Point_glo_using_L2_projection_and_aux(information *info);
void Update_Control_Point_loc_using_L2_projection(information *info);
void Update_Control_Point_aux_using_L2_projection(information *info);
// gauss point for SIGA large deformation
void Update_Gauss_points(information *info);

// calc J integral
bool get_info_J(vector<J_point_info> &jp_list, vector<J_info> &J_list, information *info, vector<double> &circle_r);
void calc_J(information *info);
void writeVTKFile(const vector<debug_J_vtk>& debug_J, const string& filename, int dim);
void J_sub_element(vector<J_sampling_point_info> &J_sampling_points, vector<J_info> &J_list, vector<J_point_info> &jp_list, vector<sub_ele_J> &sub_ele, information *info);
void normal_vector(J_info &J, double *para, int e, J_point_info &nl, vector<vector<double>> &normal, information *info);
bool calc_normalized_cross(double *cross, double *a, double *b);
void vector_normalize(double *vec, int dim);
void calc_q_gradient(int e, double *tilde_coord, int line, int face, J_info &J_list, vector<double> &q_grad, int face_for_vertex, vector<double> &q_grad_vertex, information *info);
void calc_q_gradient_r(int e, double *tilde_coord, int line, int face, J_info &J_list, vector<double> &q_grad, int face_for_vertex, vector<double> &q_grad_vertex, information *info, int r_n);
void calc_q_gradient_square_patch(int e, double *tilde_coord, int line, int face, J_info &J_list, vector<double> &q_grad, int face_for_vertex, vector<double> &q_grad_vertex, information *info);
void calc_q_gradient_square_patch_r(int e, double *tilde_coord, int line, int face, J_info &J_list, vector<double> &q_grad, int face_for_vertex, vector<double> &q_grad_vertex, information *info, int r_n);
int r_domain_index(J_info &J, int e, information *info);
void make_virtual_crack_extension_area(J_point_info &jp, J_info &J, size_t line, int e_on_curve, information *info);
void make_virtual_crack_extension_area_by_exact_derivertive(J_point_info &jp, J_info &J, size_t line, int e_on_curve, const int sub_gp_n_1d, information *info);
void make_vertex_coord(vector<int> &vertex_connectivity, vector<J_sampling_point_info> &J_sampling_points, J_info &J, int e_on_curve, int offset, information *info);
void make_virtual_crack_extension_area_at_vertex(vector<int> &vertex_connectivity, vector<J_sampling_point_info> &J_sampling_points, J_info &J, int e_on_curve, int offset, information *info);
void make_virtual_crack_extension_area_at_vertex_by_exact_derivertive(vector<int> &vertex_connectivity, vector<J_sampling_point_info> &J_sampling_points, J_info &J, int e_on_curve, int offset, const int sub_gp_n_1d, information *info);
double calc_virtual_crack_extension_area(J_info &J, int e, const int face_n, int sub_num, information *info);
double calc_q_1D(double normalized_para_1D, int face);
double calc_q(int e, vector<double> &tilde_coord, int line, int face, J_info &J_list, information *info);

// interaction integral method
void calc_polar_coord_for_auxiliary_fields(double &r, double &theta, const vector<vector<double>> &Q, const double *crack_tip_coord, const double *current_coord);
void calc_auxiliary_fields(vector<double> &aux_disp_grad, vector<double> &aux_strain_tensor, vector<double> &aux_stress_tensor, const double *r, const double *theta, const vector<vector<double>> &Q, int mode, vector<double> &D_e);
void tensor_transformation(double *target_tensor, vector<vector<double>> &tf_tensor);
void vector_transformation(double *target_vector, vector<vector<double>> &tf_vector);

// Nonlinear tool
void identify_tensor(int rank, double *A);
double tensor_norm(int rank, double *A);
void tensor_exponential(int rank, double *A_in, double *A_out);
void tensor_logarithm(int rank, double *A_in, double *A_out);
double calc_inverse(const double value);
void tensor_logarithm_derivative(int rank, double *A_in, double *A_out);
void calc_3x3_square(double *A_in, double *A_out);
double calc_3x3_trace(double *A_in);
double calc_3x3_determinant(double *A_in);
void swap_reals(double *value1, double *value2);
void sort_vector(double *vector, const int num);
void reverse_vector(double *vector, const int num);
double calc_square(const double value);
double calc_cube(const double value);
void calc_3x3_eigenvalues(double *eigenvalues, double *A_in);
void calc_3x3_eigenprojections(double *eigenprojections, double *eigenvalues, double *A_in);
void isotropic_tensor_function_derivative(int rank, double *A_in, double *A_out, double (*function)(const double variable), double (*function_derivative)(const double variable));





// Nonlinear tool
void identify_tensor(int rank, double *A);
double tensor_norm(int rank, double *A);
void tensor_exponent(int rank, double *A);
void tensor_logarithm(int rank, double *A);



// tool
double InverseMatrix_2x2(double *M);
double InverseMatrix_2x2(double M[2][2]);
double InverseMatrix_3x3(double *M);
double InverseMatrix_3x3(double M[3][3]);
long pow_int(int val, int n);
int duplicate(int total_n, int *array);
// Shape Function
double Shape_func(int I_No, double *Local_coord, int El_No, information *info);
void ShapeFunc_from_paren(double *Position_Data_param, double *Local_coord, int j, int e, information *info);
void Geo_ShapeFunc_from_paren(double *Position_Data_param, double *Local_coord, int j, int e, information *info);
void ShapeFunction1D(double *Position_Data_param, int j, int e, double *Shape, double *dShape, int select_deriv, information *info);
double dShape_func(int I_No, int xez, double *Local_coord, int El_No, information *info);
void NURBS_deriv_2D(double *Local_coord, int El_No, double *dShape_func1, double *dShape_func2, information *info);
void NURBS_deriv_3D(double *Local_coord, int El_No, double *dShape_func1, double *dShape_func2, double *dShape_func3, information *info);
double dShapeFunc_from_paren(int j, int e, information *info);
double Geo_dShapeFunc_from_paren(int j, int e, information *info);
void shape_function_1D(double knot, int dim, int e, double *Shape, information *info);
void shape_function_1D(double knot, int dim, int e, double *Shape, double *dShape, information *info);
void Geo_Shape_Function_1D(double knot, int dim, int e, double *Shape, information *info);
void Geo_Shape_Function_1D(double knot, int dim, int e, double *Shape, double *dShape, information *info);
void shape_and_dshape(double *R, double *Local_coord, int e, information *info);
void shape_and_dshape(double *R, double *dR, double *Local_coord, int e, bool calc_dR_coef_flag, information *info);
void geo_shape_and_dshape(double *R, double *Local_coord, int e, information *info);
void geo_shape_and_dshape(double *R, double *dR, double *Local_coord, int e, bool calc_dR_coef_flag, information *info);
void Bspline_shape_and_dshape(double *R, double *Local_coord, int e, information *info);
void Bspline_shape_and_dshape(double *R, double *dR, double *Local_coord, int e, bool calc_dR_coef_flag, information *info);
int calc_patch_parameter_coord(double *physical_coord, int patch_num, double *out_para_coord, information *info);
int calc_global_patch_parameter_coord(double *local_para_coord, int patch_num, double *out_para_coord, information *info);
int calc_local_patch_parameter_coord(double *global_para_coord, int patch_num, double *out_para_coord, information *info);
bool check_nonfinite(double *vec, int size);
bool is_value_finite_robust(double value);
// Postprocessing
void Make_Displacement(information *info);
void Substitute_Displacement(information *info, char **argv);
void Output_Displacement(information *info);
void calc_at_GP(information *info, int step, double time);
void calc_at_ele_vertex(information *info, int step, double time);
// output SVG K matrix
void K_output_svg(information *info);
// output octree subcell
void Output_Octree_subcell(information *info);
// paraview
void output_for_paraview_timestep(information *info, double factor);
void output_for_paraview_geometry(information *info);
void output_for_paraview_geometry_aux(information *info);
#if 0
void output_quantity_timestep(information *info, int step);
#endif
void Make_connectivity(information *info);
void Search_ele_point_2D(const int &xi, const int &eta, const int &e_x_max, const int &e_y_max, int *p_x, int *p_y, int *e_x, int *e_y, int *point);
void Search_ele_point_3D(const int &xi, const int &eta, const int &zeta, const int &e_x_max, const int &e_y_max, const int &e_z_max, int *p_x, int *p_y, int *p_z, int *e_x, int *e_y, int *e_z, int *point);
void Init_viewer_info(information *info);
void Make_info_for_viewer_for_SSIGA(information *info);
void Make_info_for_viewer(information *info);
void Make_boundary_line(information *info);
// J integral

// nonlinear postprocessing
void NL_post_information(information *info);
void data_from_point(int line_overlaying_mesh_num, double *point, int delta, information *info, const string &filename, const int average_points);
void data_from_point_L2(vector<double> &ctr_var_equivalent_stress, vector<double> &ctr_var_equivalent_plastic_strain, int line_overlaying_mesh_num, double *point, int delta, information *info, const string &filename);

// search overlapping element
void searchOverlappingEle(information *info);
int setStartEle(const int e, information *info);
bool checkInner(target_domain &td_base, target_domain &td, information *info);
bool checkInnerCenter(target_domain &td_base, int e_center, information *info);
bool checkInnerCenterEachPatch(target_domain &td_base, target_domain &td, information *info);
bool checkPosition(target_domain &td_base, double *check_para, information *info);
void addInnerEle(vector<int> &eoi_e, vector<int> &enoi_e, target_domain &td_base, information *info);
template <typename T>
void sortUniqueErase(std::vector<T> &vec);
void physical_coord(const int e, double *para, double *out_coord, information *info);
void geo_parameter_coord(const int e, double *para, double *out_coord, information *info);
void physical_coord_for_SSIGA(const int e, const double *para, double *out_coord, double *out_glo_coord, information *info);
void physical_coord_R(const int e, double *para, double *R, double *out_coord, information *info);
void geo_parameter_coord_R(const int e_local, double *R_local, double *out_coord, information *info);
void makeChildPosition(int *child_position, int i, int *parent_position, information *info);
bool search2D(target_domain &td_base, target_domain &td, information *info);
bool search2D_for_SSIGA(target_domain &td_base, target_domain &td, information *info);
void setEdge2D(int edge_num, int *target_axis, double *para, target_domain &temp);
bool search3D(target_domain &td_base, target_domain &td, information *info);
bool search3D_for_SSIGA(target_domain &td_base, target_domain &td, information *info);
bool search3D_face_and_face(target_domain &td_base, target_domain &td, information *info);
void setEdge3D(int edge_or_face, int edge_or_face_num, int *target_axis, double *para, target_domain &temp);
void elementConnectivity(information *info, vector<vector<int>> &ecn);



#endif