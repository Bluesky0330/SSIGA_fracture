// header
#include "_header.hpp"
#include "_sub.hpp"
#include "_MI3D.hpp"

using namespace std;

void Fracture_analysis(information *info)
{
	// allocation J point info
	Allocation(10, info);

	// set Displacement to disp
	info->disp = info->Displacement;

	// set 0 step displacement for J calculation
	Init_increment_field(info);

	// calculate J integral
	calc_J(info);
}

void Substitute_Displacement(information *info)
{
	// read displacement file
	string filename = "__Displacement.dat";
	FILE *fp = fopen(filename.c_str(), "r");
	if (fp == NULL)
	{
		cerr << "Error: Could not open displacement file: " << filename << endl;
		exit(1);
	}

	// first line: "num_points dim"
	int point_num = 0;
	int file_dim = 0;
	if (fscanf(fp, "%d %d", &point_num, &file_dim) != 2)
	{
		cerr << "Error: Invalid header in displacement file: " << filename << endl;
		fclose(fp);
		exit(1);
	}

	char s[256];
	fgets(s, 256, fp); // consume remainder of header line

	if (file_dim != info->DIMENSION)
	{
		cerr << "Error: Dimension mismatch in displacement file: " << filename
		     << " (file dim=" << file_dim << ", model dim=" << info->DIMENSION << ")" << endl;
		fclose(fp);
		exit(1);
	}

	const int expected_points = info->Total_Control_Point_to_mesh[Total_mesh];
	if (point_num < expected_points)
	{
		cerr << "Error: Not enough points in displacement file: " << filename
		     << " (file points=" << point_num << ", expected=" << expected_points << ")" << endl;
		fclose(fp);
		exit(1);
	}

	int p = 0;
	while (p < expected_points && fgets(s, 256, fp) != NULL)
	{
		// // for debug
		// cout << "number of points read: " << p + 1 << " / " << expected_points << "\r" << flush;

		double ux = 0.0, uy = 0.0, uz = 0.0;
		if (file_dim == 2)
		{
			if (sscanf(s, "%lf %lf", &ux, &uy) != 2)
				continue;
			uz = 0.0;
		}
		else if (file_dim == 3)
		{
			 if (sscanf(s, "%lf %lf %lf", &ux, &uy, &uz) != 3)
				continue;
		}

		for (int d = 0; d < info->DIMENSION; d++)
		{
			if (d == 0) info->Displacement[p * info->DIMENSION + d] = ux;
			else if (d == 1) info->Displacement[p * info->DIMENSION + d] = uy;
			else if (d == 2) info->Displacement[p * info->DIMENSION + d] = uz;
		}
		p++;
	}

	if (p < expected_points)
	{
		cerr << "Error: Not enough displacement data in file: " << filename << endl;
		fclose(fp);
		exit(1);
	}

	fclose(fp);
}

void Init_increment_field(information *info)
{
	for (int i = 0; i < info->Total_Control_Point_to_mesh[Total_mesh] * info->DIMENSION; i++)
	{
		info->disp_increment[i] = 0.0;
		info->disp_overlay_increment[i] = 0.0;
	}

	gp_switch(true, info);

	#pragma omp parallel for collapse(1)
	for (int i = 0; i < info->Total_Element_to_mesh[Total_mesh]; i++)
	{
		for (int j = 0; j < info->gp[i].n(); j++)
			info->gp[i].equivalent_plastic_strain_increment()[j] = 0.0;
	}
}

vector<debug_J_vtk> debug_J;
vector<int> e_index;

bool get_info_J(vector<J_point_info> &jp_list, vector<J_info> &J_list, information *info, vector<double> &circle_r)
{
	if (info->c.INTEGRAL_DOMAIN_TYPE == 0) // 特異パッチ
	{
		int temp_p = info->Total_Patch_to_mesh[1];
	
		jp_list.emplace_back(info, temp_p + 0, 1, 0, 1, 2);
		jp_list.emplace_back(info, temp_p + 4, 1, 0, 1, 2);
	
		J_list.emplace_back(temp_p + 0, 1, 0, 0, 10/*sub_n*/);
		J_list.emplace_back(temp_p + 1, 1, 0, 0, 10/*sub_n*/);
		J_list.emplace_back(temp_p + 2, 1, 0, 0, 10/*sub_n*/);
		J_list.emplace_back(temp_p + 3, 1, 0, 0, 10/*sub_n*/);
		J_list.emplace_back(temp_p + 4, 1, 0, 1, 10/*sub_n*/);
		J_list.emplace_back(temp_p + 5, 1, 0, 1, 10/*sub_n*/);
		J_list.emplace_back(temp_p + 6, 1, 0, 1, 10/*sub_n*/);
		J_list.emplace_back(temp_p + 7, 1, 0, 1, 10/*sub_n*/);
	}
	else if (info->c.INTEGRAL_DOMAIN_TYPE == 1) // SQUARE_PATCH
	{
		jp_list.emplace_back(info, 0 /*patch*/, 1 /*crack_dir*/, 0 /*r_dir*/, 1 /*crack_dir*/, 2 /*theta_dir*/);

		J_list.emplace_back(0 /*patch*/, 1 /*crack_dir*/, 0 /*r_dir*/, 0 /*normal_info_num(jp_list_num)*/, 1 /*sub_n*/);
		J_list.emplace_back(1 /*patch*/, 1 /*crack_dir*/, 0 /*r_dir*/, 0 /*normal_info_num(jp_list_num)*/, 1 /*sub_n*/);
		J_list.emplace_back(2 /*patch*/, 1 /*crack_dir*/, 0 /*r_dir*/, 0 /*normal_info_num(jp_list_num)*/, 1 /*sub_n*/);
		J_list.emplace_back(3 /*patch*/, 1 /*crack_dir*/, 0 /*r_dir*/, 0 /*normal_info_num(jp_list_num)*/, 1 /*sub_n*/);
	}
	else if (info->c.INTEGRAL_DOMAIN_TYPE == 2) // 卒研でつかったローカル
	{
		int temp_p = info->Total_Patch_to_mesh[1];
	
		jp_list.emplace_back(info, temp_p + 0, 1, 0, 1, 2);
		jp_list.emplace_back(info, temp_p + 1, 1, 0, 1, 2);
	
		J_list.emplace_back(temp_p + 0, 1, 0, 0, 10 /*sub_n*/);
		J_list.emplace_back(temp_p + 2, 1, 0, 0, 10 /*sub_n*/);
		J_list.emplace_back(temp_p + 4, 1, 0, 0, 10 /*sub_n*/);
		J_list.emplace_back(temp_p + 6, 1, 0, 0, 10 /*sub_n*/);
		J_list.emplace_back(temp_p + 1, 1, 0, 1, 10 /*sub_n*/);
		J_list.emplace_back(temp_p + 3, 1, 0, 1, 10 /*sub_n*/);
		J_list.emplace_back(temp_p + 5, 1, 0, 1, 10 /*sub_n*/);
		J_list.emplace_back(temp_p + 7, 1, 0, 1, 10 /*sub_n*/);
	}
	else if (info->c.INTEGRAL_DOMAIN_TYPE == 3) // Surface Center Crack at the hole in a Plate
	{
		int temp_p = info->Total_Patch_to_mesh[1];
	
		jp_list.emplace_back(info, temp_p + 0,  1, 0, 1, 2);
		jp_list.emplace_back(info, temp_p + 8,  1, 0, 1, 2);
		jp_list.emplace_back(info, temp_p + 16, 1, 0, 1, 2);
		jp_list.emplace_back(info, temp_p + 24, 1, 0, 1, 2);
	
		J_list.emplace_back(temp_p + 0, 1, 0, 0,  5/*sub_n*/);
		J_list.emplace_back(temp_p + 1, 1, 0, 0,  5/*sub_n*/);
		J_list.emplace_back(temp_p + 2, 1, 0, 0,  5/*sub_n*/);
		J_list.emplace_back(temp_p + 3, 1, 0, 0,  5/*sub_n*/);
		J_list.emplace_back(temp_p + 4, 1, 0, 0,  5/*sub_n*/);
		J_list.emplace_back(temp_p + 5, 1, 0, 0,  5/*sub_n*/);
		J_list.emplace_back(temp_p + 6, 1, 0, 0,  5/*sub_n*/);
		J_list.emplace_back(temp_p + 7, 1, 0, 0,  5/*sub_n*/);
		J_list.emplace_back(temp_p + 8, 1, 0, 1,  5/*sub_n*/);
		J_list.emplace_back(temp_p + 9, 1, 0, 1,  5/*sub_n*/);
		J_list.emplace_back(temp_p + 10, 1, 0, 1, 5 /*sub_n*/);
		J_list.emplace_back(temp_p + 11, 1, 0, 1, 5 /*sub_n*/);
		J_list.emplace_back(temp_p + 12, 1, 0, 1, 5 /*sub_n*/);
		J_list.emplace_back(temp_p + 13, 1, 0, 1, 5 /*sub_n*/);
		J_list.emplace_back(temp_p + 14, 1, 0, 1, 5 /*sub_n*/);
		J_list.emplace_back(temp_p + 15, 1, 0, 1, 5 /*sub_n*/);
		J_list.emplace_back(temp_p + 16, 1, 0, 2, 5 /*sub_n*/);
		J_list.emplace_back(temp_p + 17, 1, 0, 2, 5 /*sub_n*/);
		J_list.emplace_back(temp_p + 18, 1, 0, 2, 5 /*sub_n*/);
		J_list.emplace_back(temp_p + 19, 1, 0, 2, 5 /*sub_n*/);
		J_list.emplace_back(temp_p + 20, 1, 0, 2, 5 /*sub_n*/);
		J_list.emplace_back(temp_p + 21, 1, 0, 2, 5 /*sub_n*/);
		J_list.emplace_back(temp_p + 22, 1, 0, 2, 5 /*sub_n*/);
		J_list.emplace_back(temp_p + 23, 1, 0, 2, 5 /*sub_n*/);
		J_list.emplace_back(temp_p + 24, 1, 0, 3, 5 /*sub_n*/);
		J_list.emplace_back(temp_p + 25, 1, 0, 3, 5 /*sub_n*/);
		J_list.emplace_back(temp_p + 26, 1, 0, 3, 5 /*sub_n*/);
		J_list.emplace_back(temp_p + 27, 1, 0, 3, 5 /*sub_n*/);
		J_list.emplace_back(temp_p + 28, 1, 0, 3, 5 /*sub_n*/);
		J_list.emplace_back(temp_p + 29, 1, 0, 3, 5 /*sub_n*/);
		J_list.emplace_back(temp_p + 30, 1, 0, 3, 5 /*sub_n*/);
		J_list.emplace_back(temp_p + 31, 1, 0, 3, 5 /*sub_n*/);
	}
	else if (info->c.INTEGRAL_DOMAIN_TYPE == 4) //矩形パッチ
	{
		// #define SQUARE_PATCH
		int temp_p = info->Total_Patch_to_mesh[1];
	
		jp_list.emplace_back(info, temp_p + 0,  1, 0, 1, 2);
		jp_list.emplace_back(info, temp_p + 4,  1, 0, 1, 2);
	
		J_list.emplace_back(temp_p + 0, 1, 0, 0, 3/*sub_n*/);
		J_list.emplace_back(temp_p + 1, 1, 0, 0, 3/*sub_n*/);
		J_list.emplace_back(temp_p + 2, 1, 0, 0, 3/*sub_n*/);
		J_list.emplace_back(temp_p + 3, 1, 0, 0, 3/*sub_n*/);
		J_list.emplace_back(temp_p + 4, 1, 0, 1, 3/*sub_n*/);
		J_list.emplace_back(temp_p + 5, 1, 0, 1, 3/*sub_n*/);
		J_list.emplace_back(temp_p + 6, 1, 0, 1, 3/*sub_n*/);
		J_list.emplace_back(temp_p + 7, 1, 0, 1, 3/*sub_n*/);
	}
	else if (info->c.INTEGRAL_DOMAIN_TYPE == 5) // half of Surface Center Crack at the hole in a Plate
	{
		int temp_p = info->Total_Patch_to_mesh[1];
	
		jp_list.emplace_back(info, temp_p + 16, 1, 0, 1, 2);
		jp_list.emplace_back(info, temp_p + 24, 1, 0, 1, 2);
	
		J_list.emplace_back(temp_p + 16, 1, 0, 0, 5/*sub_n*/);
		J_list.emplace_back(temp_p + 17, 1, 0, 0, 5/*sub_n*/);
		J_list.emplace_back(temp_p + 18, 1, 0, 0, 5/*sub_n*/);
		J_list.emplace_back(temp_p + 19, 1, 0, 0, 5/*sub_n*/);
		J_list.emplace_back(temp_p + 20, 1, 0, 0, 5/*sub_n*/);
		J_list.emplace_back(temp_p + 21, 1, 0, 0, 5/*sub_n*/);
		J_list.emplace_back(temp_p + 22, 1, 0, 0, 5/*sub_n*/);
		J_list.emplace_back(temp_p + 23, 1, 0, 0, 5/*sub_n*/);
		J_list.emplace_back(temp_p + 24, 1, 0, 1, 5/*sub_n*/);
		J_list.emplace_back(temp_p + 25, 1, 0, 1, 5/*sub_n*/);
		J_list.emplace_back(temp_p + 26, 1, 0, 1, 5/*sub_n*/);
		J_list.emplace_back(temp_p + 27, 1, 0, 1, 5/*sub_n*/);
		J_list.emplace_back(temp_p + 28, 1, 0, 1, 5/*sub_n*/);
		J_list.emplace_back(temp_p + 29, 1, 0, 1, 5/*sub_n*/);
		J_list.emplace_back(temp_p + 30, 1, 0, 1, 5/*sub_n*/);
		J_list.emplace_back(temp_p + 31, 1, 0, 1, 5/*sub_n*/);
	}
	else if (info->c.INTEGRAL_DOMAIN_TYPE == 6) // pipe bending for through-wall crack
	{
		int temp_p = info->Total_Patch_to_mesh[1];
	
		jp_list.emplace_back(info, temp_p + 0, 1, 0, 1, 2);
		jp_list.emplace_back(info, temp_p + 0, 1, 0, 1, 2);
	
		J_list.emplace_back(temp_p + 0, 1, 0, 0, 5/*sub_n*/);
		J_list.emplace_back(temp_p + 1, 1, 0, 0, 5/*sub_n*/);
		J_list.emplace_back(temp_p + 2, 1, 0, 0, 5/*sub_n*/);
		J_list.emplace_back(temp_p + 3, 1, 0, 0, 5/*sub_n*/);
		J_list.emplace_back(temp_p + 0, 1, 0, 1, 5/*sub_n*/);
		J_list.emplace_back(temp_p + 1, 1, 0, 1, 5/*sub_n*/);
		J_list.emplace_back(temp_p + 2, 1, 0, 1, 5/*sub_n*/);
		J_list.emplace_back(temp_p + 3, 1, 0, 1, 5/*sub_n*/);
	}
	else if (info->c.INTEGRAL_DOMAIN_TYPE == 7) // half of Surface Center Crack at the hole in a Plate ( one - eighth )
	{
		int temp_p = info->Total_Patch_to_mesh[1];
	
		jp_list.emplace_back(info, temp_p + 0, 1, 0, 1, 2);
		jp_list.emplace_back(info, temp_p + 4, 1, 0, 1, 2);
	
		J_list.emplace_back(temp_p + 0, 1, 0, 0, 3/*sub_n*/);
		J_list.emplace_back(temp_p + 1, 1, 0, 0, 3/*sub_n*/);
		J_list.emplace_back(temp_p + 2, 1, 0, 0, 3/*sub_n*/);
		J_list.emplace_back(temp_p + 3, 1, 0, 0, 3/*sub_n*/);
		J_list.emplace_back(temp_p + 4, 1, 0, 1, 3/*sub_n*/);
		J_list.emplace_back(temp_p + 5, 1, 0, 1, 3/*sub_n*/);
		J_list.emplace_back(temp_p + 6, 1, 0, 1, 3/*sub_n*/);
		J_list.emplace_back(temp_p + 7, 1, 0, 1, 3/*sub_n*/);

	}
	else
	{
		printf("Error: Invalid INTEGRAL_DOMAIN_TYPE\n");
		exit(1);
	}

	// ---------------------------------------------------------------------
	// xi (r_dir) 方向の積分領域の設定
	//   R_MAX_ONLY は設定ファイルの XI_MAX_ONLY (sub_pre.cpp で読み込み) で決まる
	//   R_MAX_ONLY = true : 最大領域(xi 方向の全要素)のみで計算 (従来と同じ)。FIRST/LAST は無視
	//   R_MAX_ONLY = false: xi 方向の先頭(き裂前縁側)から
	//                       R_ELE_FIRST ～ R_ELE_LAST 要素分 (1始まり, 両端含む) の領域を
	//                       1要素ずつ増やしながらそれぞれ計算する
	//   例: R_ELE_FIRST = 2, R_ELE_LAST = 4 -> 2要素領域, 3要素領域, 4要素領域
	// ---------------------------------------------------------------------
	{
		const bool R_MAX_ONLY = (info->c.XI_MAX_ONLY != 0);
		const int R_ELE_FIRST = 1;
		const int R_ELE_LAST = 10;

		for (size_t i = 0; i < J_list.size(); i++)
			J_list[i].set_r_domain(R_MAX_ONLY, R_ELE_FIRST, R_ELE_LAST, info);
	}
	return true;
}


// calc J integral
void calc_J(information *info)
{
	cout << "start calc_J" << endl;

	#if 0
	return;
	#endif

	constexpr int sub_gp_n_1d = 4;
	constexpr int sub_gp_n = sub_gp_n_1d * sub_gp_n_1d * sub_gp_n_1d;

	constexpr int face_n = 2;

	static vector<J_point_info> jp_list;
	static vector<J_info> J_list;

	static vector<vector<int>> vertex_connectivity; // vertex connectivity for each patch
	static vector<J_sampling_point_info> J_sampling_points; // sampling points (vertices) for J integral calculation

	static vector<sub_ele_J> sub_ele;

	static vector<double> sub_gp_para(sub_gp_n * info->DIMENSION, 0.0);
	static vector<double> sub_gp_weight(sub_gp_n, 0.0);
	static vector<double> sub_gp_para_1d_dummy(sub_gp_n * info->DIMENSION, 0.0);
	static vector<double> sub_gp_weight_1d_dummy(sub_gp_n, 0.0);

	static vector<double> circle_r(2, 1.0);

	static bool isInitialized = false;
	if (!isInitialized)
	{

		Gauss_point(info, sub_gp_n_1d, sub_gp_weight.data(), sub_gp_para.data(), sub_gp_weight_1d_dummy.data(), sub_gp_para_1d_dummy.data());

		isInitialized = get_info_J(jp_list, J_list, info, circle_r);

		// set e_list
		for (size_t i = 0; i < J_list.size(); i++)
		{
			int current_p = J_list[i].p;
			int current_e = 0;
			for (int j = 0; j < current_p; j++)
			{
				int temp_e = 1;
				for (int k = 0; k < info->DIMENSION; k++)
					temp_e *= info->No_Control_point[j * info->DIMENSION + k] - info->Order[j * info->DIMENSION + k];
				current_e += temp_e;
			}
			int ele_n = 1;
			for (int j = 0; j < info->DIMENSION; j++)
				ele_n *= info->No_Control_point[current_p * info->DIMENSION + j] - info->Order[current_p * info->DIMENSION + j];

			// resize e_list
			int dir = J_list[i].crack_dir;
			int size = info->No_Control_point[current_p * info->DIMENSION + dir] - info->Order[current_p * info->DIMENSION + dir];
			J_list[i].e_list.resize(size);
	
			// xi 方向の積分領域が未設定なら最大領域のみ
			if (J_list[i].r_domain_n.empty())
				J_list[i].set_r_domain(true, 1, 1, info);
			const int r_n_max = J_list[i].r_domain_n.back(); // 最大の積分領域の xi 方向要素数

			for (int j = 0; j < ele_n; j++)
			{
				int e = j + current_e;
				// 最大の積分領域の外側の要素は使わない
				if (info->ENC[e * info->DIMENSION + J_list[i].r_dir] >= r_n_max)
					continue;
				int enc = info->ENC[e * info->DIMENSION + J_list[i].crack_dir];
				J_list[i].e_list[enc].emplace_back(e);
			}
		}

		// init jp_list
		for (size_t i = 0; i < jp_list.size(); i++)
		{
			size_t index = 0;
			for (size_t j = 0; j < J_list.size(); j++)
			{
				if (J_list[j].p == jp_list[i].p)
				{
					index = j;
					break;
				}
			}
			J_info &temp = J_list[index];
			jp_list[i].init(temp, info);
		}

		// debug output
		#if 0
		for (size_t i = 0; i < J_list.size(); i++)
		{
			printf("J_list[%d]: %d %d %d\n", i, J_list[i].p, J_list[i].crack_dir, J_list[i].r_dir);
			for (int j = 0; j < J_list[i].e_list.size(); j++)
			{
				printf("\t");
				for (int k = 0; k < J_list[i].e_list[j].size(); k++)
					printf("%d ", J_list[i].e_list[j][k]);
				printf("\n");
			}
		}
		#endif

		// debug vtk output
		#if 0
		// init debug_J_vtk
		e_index.resize(info->Total_Element_to_mesh[Total_mesh], -1);
		size_t total_num_J_vtk = 0;
		int pow_ng = pow_int(info->c.NUM_GAUSS_POINTS, info->DIMENSION);
		const int face_n = 2;
		int e_counter = 0;
		for (size_t i = 0; i < J_list.size(); i++)
		{
			for (size_t j = 0; j < J_list[i].e_list.size(); j++)
			{
				total_num_J_vtk += J_list[i].e_list[j].size() * J_list[i].sub_n * face_n * pow_ng;
				
				for (size_t k = 0; k < J_list[i].e_list[j].size(); k++)
				{
					int e = J_list[i].e_list[j][k];
					if (e_index[e] == -1)
					{
						e_index[e] = e_counter;
						e_counter++;
					}
				}
			}
		}
		debug_J.reserve(total_num_J_vtk);
		for (size_t i = 0; i < total_num_J_vtk; i++)
		{
			debug_J.emplace_back(info->DIMENSION);
		}
		#endif
		
		// search curve element (e_on_curve) for each line of each jp_list
		for (size_t i = 0; i < jp_list.size(); i++)
		{
			J_point_info &jp = jp_list[i];
			int index = 0;
			for (size_t j = 0; j < J_list.size(); j++)
			{
				if (J_list[j].p == jp.p)
				{
					index = j;
					break;
				}
			}

			for (size_t j = 0; j < J_list[index].e_list.size(); j++)
			{
				int &e_on_curve = jp.e_on_curve[j];
				e_on_curve = -1;
				int crack_dir = jp.crack_dir;
				int target_e = J_list[index].e_list[j][0]; // e_list has same ENC
				for (size_t k = 0; k < jp.ele_in_normal_patch.size(); k++)
				{
					int e = jp.ele_in_normal_patch[k];
					if (info->ENC[e * info->DIMENSION + crack_dir] == info->ENC[target_e * info->DIMENSION + crack_dir])
					{
						e_on_curve = e;
						break;
					}
				}
				if (e_on_curve == -1)
				{
					printf("error: e_on_curve not found\n");
					exit(1);
				}
			}
		}

		// make connectivity for vertex points
		// (隣接する jp_list の端の頂点は共有する。共有相手が無い端 = 前縁の両端(自由表面))
		vertex_connectivity.clear();
		J_sampling_points.clear();
		vertex_connectivity.resize(jp_list.size());
		class start_end_status {
		public:
			int jp_list_index; // index of jp_list
			int e;
			bool isEndPoint; // false: start point, true: end point

			start_end_status(int jp_list_index, int element_index, bool is_end_point) : jp_list_index(jp_list_index), e(element_index), isEndPoint(is_end_point) {}
		};

		vector<start_end_status> a;
		int counter = 0;
		for (size_t i = 0; i < jp_list.size(); i++)
		{

			int start_e = jp_list[i].e_on_curve.front();
			int end_e = jp_list[i].e_on_curve.back();

			a.emplace_back(i, start_e, false);
			a.emplace_back(i, end_e, true);

			vector<start_end_status> c;
			c.emplace_back(i, start_e, false);
			c.emplace_back(i, end_e, true);

			// search start point
			vector<bool> isFound(c.size(), false);
			vector<int> opp_jp_list_index(c.size());
			vector<bool> opp_isEndPoint(c.size(), false);
			for (size_t j = 0; j < c.size(); j++)
			{
				
				if (c[j].e < 0 ||
				    static_cast<size_t>(c[j].e) >= info->ecn.size())
				{
				    fprintf(stderr,
				            "Invalid ecn index: i=%zu, j=%zu, e=%d, ecn_size=%zu\n",
				            i, j, c[j].e, info->ecn.size());
				    exit(1);
				}

				vector<int> &target_ecn = info->ecn[c[j].e];
				for (size_t k = 0; k < a.size(); k++)
				{
					bool found = false;

					if (a[k].jp_list_index == static_cast<int>(i))
						continue;

					for (size_t l = 0; l < target_ecn.size(); l++)
						if (target_ecn[l] == a[k].e)
						{
							found = true;
							break;
						}

					if (found)
					{
						isFound[j] = true;
						opp_jp_list_index[j] = a[k].jp_list_index;
						if (a[k].isEndPoint)
							opp_isEndPoint[j] = true;
					}
				}
			}

			for (size_t j = 0; j < jp_list[i].e_on_curve.size() * jp_list[i].sub_n + 1; j++)
			{
				//start
				if (j == 0 && isFound[0])
				{
				    const int opp = opp_jp_list_index[0];
					
				    if (opp < 0 ||
				        static_cast<size_t>(opp) >= vertex_connectivity.size() ||
				        vertex_connectivity[opp].empty())
				    {
				        fprintf(stderr, "Invalid start vertex connectivity\n");
				        exit(1);
				    }
				
				    int temp_val = opp_isEndPoint[0]
				        ? vertex_connectivity[opp].back()
				        : vertex_connectivity[opp].front();
				
				    vertex_connectivity[i].emplace_back(temp_val);
				    continue;
				}

				vertex_connectivity[i].emplace_back(counter++);

				//end
				if (j == jp_list[i].e_on_curve.size() * jp_list[i].sub_n && isFound[1])
				{
				    const int opp = opp_jp_list_index[1];
					
				    if (opp < 0 ||
				        static_cast<size_t>(opp) >= vertex_connectivity.size() ||
				        vertex_connectivity[opp].empty())
				    {
				        fprintf(stderr, "Invalid end vertex connectivity\n");
				        exit(1);
				    }
				
				    int temp_val = opp_isEndPoint[1]
				        ? vertex_connectivity[opp].back()
				        : vertex_connectivity[opp].front();
				
				    vertex_connectivity[i].emplace_back(temp_val);
				    continue;
				}
			}
		}
		J_sampling_points.resize(counter, J_sampling_point_info(info->DIMENSION));
		for (size_t i = 0; i < J_sampling_points.size(); i++)
			J_sampling_points[i].J_val_r.assign(J_list[0].r_domain_n.size(), 0.0);

		// calc vertual crack extension area (sub-interval centers) and vertex coordinates
		for (size_t i = 0; i < jp_list.size(); i++)
		{
			J_point_info &jp = jp_list[i];
			int index = 0;
			for (size_t j = 0; j < J_list.size(); j++)
			{
				if (J_list[j].p == jp.p)
				{
					index = j;
					break;
				}
			}

			for (size_t j = 0; j < J_list[index].e_list.size(); j++)
			{
				// ローカルかグローバルかの判定
				bool islocal = (jp.e_on_curve[j] >= info->Total_Element_to_mesh[1]);

				make_virtual_crack_extension_area(jp, J_list[i], j, jp.e_on_curve[j], islocal, sub_gp_para_1d_dummy.data(), sub_gp_weight_1d_dummy.data(), sub_gp_n_1d, info);
				make_vertex_coord(vertex_connectivity[i], J_sampling_points, J_list[i], jp.e_on_curve[j], islocal, j * jp.sub_n, info);
			}
		}

		// calc vertual crack extension area at vertex
		for (size_t i = 0; i < jp_list.size(); i++)
		{
			J_point_info &jp = jp_list[i];
			int index = 0;
			for (size_t j = 0; j < J_list.size(); j++)
			{
				if (J_list[j].p == jp.p)
				{
					index = j;
					break;
				}
			}

			for (size_t j = 0; j < J_list[index].e_list.size(); j++)
				make_virtual_crack_extension_area_at_vertex(vertex_connectivity[i], J_sampling_points, J_list[i], j * jp.sub_n, sub_gp_para_1d_dummy.data(), sub_gp_weight_1d_dummy.data(), sub_gp_n_1d, info);
		}

		// alloc sub_ele
		cout << "start allocation" << endl;
		#pragma omp parallel
		{
			// スレッドローカルの一時バッファ
			vector<sub_ele_J> local_sub_ele;
			local_sub_ele.reserve(1000); // 必要に応じて適当な見積もり

			#pragma omp for nowait schedule(dynamic)
			for (size_t i = 0; i < J_list.size(); i++)
				for (size_t j = 0; j < J_list[i].e_list.size(); j++)
					for (size_t k = 0; k < J_list[i].e_list[j].size(); k++)
						for (int l = 0; l < J_list[i].sub_n; l++)
							for (int m = 0; m < face_n; m++)
							{
								int jp_list_index = J_list[i].normal_info_num;
								int e = J_list[i].e_list[j][k];
								int face_for_vertex = (m == 0) ? 1 : 0;
								vector<int> &target_vcn = vertex_connectivity[jp_list_index];
								int vertex_connectivity_index = (m == 0) ? target_vcn[j * J_list[i].sub_n + l] : target_vcn[j * J_list[i].sub_n + l + 1];
								local_sub_ele.emplace_back(sub_gp_n_1d, sub_gp_n, e, info->Element_patch[e], J_list[i].sub_n, face_n, j, l, m, i, jp_list_index, J_list[i].crack_dir, sub_gp_para.data(), sub_gp_weight.data(), face_for_vertex, vertex_connectivity_index);
							}

			#pragma omp critical (sub_ele_merge_lock)
			{
				// 各スレッドの結果を結合
				sub_ele.insert(sub_ele.end(), local_sub_ele.begin(), local_sub_ele.end());
			}
		}
		
		// init sub_ele
		cout << "start init" << endl;
		#pragma omp parallel for schedule(dynamic)
		for (size_t i = 0; i < sub_ele.size(); i++)
			sub_ele[i].init(info);
	}

	// calc J
	J_sub_element(J_sampling_points, J_list, jp_list, sub_ele, info);

	// debug output SIF in MODE1
	std::ofstream output_sif_file("output_sif.txt");
	if (!output_sif_file.is_open())
	{
		std::cerr << "Error: Cannot open output_sif.txt" << std::endl;
	}
	else
	{
		output_sif_file << std::scientific << std::setprecision(15);
		output_sif_file << "type, id1, id2, x, y, theta_deg, K, J, r_ele_n\n"; // vertex: id1=頂点番号, id2=-1 / center: id1=jp_list番号, id2=区間番号
	}

	const double E_prime = E / (1.0 - nu * nu);

	const size_t nd_out = J_list[0].r_domain_n.size();

	auto output_row = [&](const char *type, long id1, long id2, const double *xy, double J, int r_ele_n)
	{
		if (info->c.CRACK_TYPE == 1) // symmetric
			J *= 2.0;
		double K = sqrt(E_prime * J);
		double theta_deg = atan2(xy[1] / circle_r[1], xy[0] / circle_r[0]) * 180.0 / M_PI;
		printf("r_ele_n: %d %s %ld %ld (x,y,θ,K,J): %.15e %.15e %.15e %.15e %.15e\n", r_ele_n, type, id1, id2, xy[0], xy[1], theta_deg, K, J);
		if (output_sif_file.is_open())
			output_sif_file << type << " " << id1 << " " << id2 << " " << xy[0] << " " << xy[1] << " " << theta_deg << " " << K << " " << J << " " << r_ele_n << "\n";
	};

	for (size_t d = 0; d < nd_out; d++)
	{
		const int r_ele_n = J_list[0].r_domain_n[d];
		vector<bool> vertex_done(J_sampling_points.size(), false);

		printf("domain: %d\n", d+1);
		if (output_sif_file.is_open())
			output_sif_file << "domain: " << d+1 << "\n";

		auto output_vertex = [&](int v)
		{
			if (vertex_done[v])
				return;
			vertex_done[v] = true;
			output_row("vertex", v, -1, J_sampling_points[v].coord.data(), J_sampling_points[v].J_val_r[d], r_ele_n);
		};

		for (size_t i = 0; i < jp_list.size(); i++)
		{
			const vector<int> &vc = vertex_connectivity[i];
			for (size_t j = 0; j < jp_list[i].J_val_r[d].size(); j++)
			{
				output_vertex(vc[j]); // 区間始端の頂点
				output_row("center", i, j, jp_list[i].coord[j].data(), jp_list[i].J_val_r[d][j], r_ele_n);
				output_vertex(vc[j + 1]); // 区間終端の頂点
			}
		}
		printf("\n");
		if (output_sif_file.is_open())
			output_sif_file << "\n";
	}
	printf("\n");
	if (output_sif_file.is_open())
		output_sif_file.close();

	// debug vtk output by using debug_J
	#if 0
	writeVTKFile(debug_J, "debug_J.vtk", info->DIMENSION);
	#endif
}


void writeVTKFile(const std::vector<debug_J_vtk>& debug_J, const std::string& filename, int dim)
{
    std::ofstream file(filename);
    
    if (!file.is_open()) {
        std::cerr << "Error: Cannot open file " << filename << std::endl;
        return;
    }

    // VTKファイルヘッダー
    file << "# vtk DataFile Version 3.0\n";
    file << "Debug J VTK output\n";
    file << "ASCII\n";
    file << "DATASET UNSTRUCTURED_GRID\n\n";
    
    // ポイント数
    size_t numPoints = debug_J.size();
    file << "POINTS " << numPoints << " double\n";
    
    // 座標データの出力
    for (const auto& point : debug_J) {
        for (int i = 0; i < dim; i++) {
            file << std::fixed << std::setprecision(6) << point.coord[i];
            if (i < dim - 1) file << " ";
        }
        // 2Dの場合は3次元目に0を追加
        if (dim == 2) {
            file << " 0.0";
        }
        file << "\n";
    }

    // セルデータ（各点を独立したセルとして扱う）
    file << "\nCELLS " << numPoints << " " << numPoints * 2 << "\n";
    for (size_t i = 0; i < numPoints; i++) {
        file << "1 " << i << "\n";
    }

    // セルタイプ（VTK_VERTEX = 1）
    file << "\nCELL_TYPES " << numPoints << "\n";
    for (size_t i = 0; i < numPoints; i++) {
        file << "1\n";
    }

    // ポイントデータ
    file << "\nPOINT_DATA " << numPoints << "\n";

    // スカラーデータ q
    file << "SCALARS q double 1\n";
    file << "LOOKUP_TABLE default\n";
    for (const auto& point : debug_J) {
        file << std::fixed << std::setprecision(6) << point.q << "\n";
    }

    // ベクトルデータ q_grad
    file << "\nVECTORS q_grad double\n";
    for (const auto& point : debug_J) {
        for (int i = 0; i < dim; i++) {
            file << std::fixed << std::setprecision(6) << point.q_grad[i];
            if (i < dim - 1) file << " ";
        }
        // 2Dの場合は3次元目に0を追加
        if (dim == 2) {
            file << " 0.0";
        }
        file << "\n";
    }

    // ベクトルデータ normal
    file << "\nVECTORS normal double\n";
    for (const auto& point : debug_J) {
        for (int i = 0; i < dim; i++) {
            file << std::fixed << std::setprecision(6) << point.normal[i];
            if (i < dim - 1) file << " ";
        }
        // 2Dの場合は3次元目に0を追加
        if (dim == 2) {
            file << " 0.0";
        }
        file << "\n";
    }

    file.close();
    std::cout << "VTK file written to: " << filename << std::endl;
}

// 変位要素のパラメータ座標(tilde座標)から物理座標を求める
void calc_coord_from_tilde_para(int e, bool islocal, vector<double> &para, vector<double> &coord, information *info)
{
	for (int i = 0; i < info->DIMENSION; i++)
		coord[i] = 0.0;

	vector<double> R(MAX_NO_CP_ON_ELEMENT);
	if (!islocal)
	{
		shape_and_dshape(R.data(), para.data(), e, info);
		for (int m = 0; m < info->No_Control_point_ON_ELEMENT[info->Element_patch[e]]; m++)
			for (int n = 0; n < info->DIMENSION; n++)
				coord[n] += R[m] * info->Node_Coordinate[info->Controlpoint_of_Element[e * MAX_NO_CP_ON_ELEMENT + m] * (info->DIMENSION + 1) + n];
	}
	else
	{
		vector<double> para_glo(info->DIMENSION, 0.0);
		int ele_glo = trans_local_para_to_global_para(e, para.data(), para_glo.data(), info);
		shape_and_dshape(R.data(), para_glo.data(), ele_glo, info);
		for (int m = 0; m < info->No_Control_point_ON_ELEMENT[info->Element_patch[ele_glo]]; m++)
			for (int n = 0; n < info->DIMENSION; n++)
				coord[n] += R[m] * info->Node_Coordinate[info->Controlpoint_of_Element[ele_glo * MAX_NO_CP_ON_ELEMENT + m] * (info->DIMENSION + 1) + n];
	}
}

// グローバル要素用の Make_a_tilde_prime に対応するローカル要素(SS-IGA)版
void Make_a_tilde_prime_for_SSIGA(int ele_disp, double *para_disp, double *a, information *info, int crack_dir, double delta)
{
	const int dim = info->DIMENSION;

	vector<double> para_geo(dim, 0.0); // ローカル形状要素パラメータ座標
	vector<double> para_glo(dim, 0.0); // グローバル要素パラメータ座標

	int ele_geo = trans_local_para_to_local_geo_para(ele_disp, para_disp, para_geo.data(), info);
	int ele_glo = trans_local_para_to_global_para(ele_disp, para_disp, para_glo.data(), info);

	vector<double> R_geo(MAX_NO_CP_ON_ELEMENT);
	vector<double> R_glo(MAX_NO_CP_ON_ELEMENT);
	vector<double> dR_geo(MAX_NO_CP_ON_ELEMENT * dim);
	vector<double> dR_glo(MAX_NO_CP_ON_ELEMENT * dim);

	geo_shape_and_dshape(R_geo.data(), dR_geo.data(), para_geo.data(), ele_geo, false, info);
	shape_and_dshape(R_glo.data(), dR_glo.data(), para_glo.data(), ele_glo, false, info);

	const int n_geo = info->Geo_No_Control_point_ON_ELEMENT[info->Geo_Element_patch[ele_geo]];
	const int n_glo = info->No_Control_point_ON_ELEMENT[info->Element_patch[ele_glo]];

	// 変位要素空間の微分によって生じる定数 (Make_a_q_for_SSIGA の coef_flag = true と同じ)
	for (int i = 0; i < dim; i++)
	{
		double coef = dShapeFunc_from_paren(i, ele_disp, info);
		for (int j = 0; j < n_geo; j++)
			dR_geo[j * dim + i] *= coef;
	}

	// サブ要素空間の微分によって生じる定数
	vector<double> coef_sub(dim, 1.0);
	coef_sub[crack_dir] = delta;
	for (int i = 0; i < dim; i++)
		for (int j = 0; j < n_geo; j++)
			dR_geo[j * dim + i] *= coef_sub[i];

	vector<double> a_geo(dim * dim, 0.0);
	vector<double> b_glo(dim * dim, 0.0);
	for (int i = 0; i < dim; i++)
		for (int j = 0; j < dim; j++)
		{
			for (int k = 0; k < n_geo; k++)
			{
				int id0 = info->Geo_Controlpoint_of_Element[ele_geo * MAX_NO_CP_ON_ELEMENT + k] * (dim + 1) + i;
				a_geo[i * dim + j] += dR_geo[k * dim + j] * info->Geo_Node_Coordinate[id0];
			}
			for (int k = 0; k < n_glo; k++)
			{
				int id0 = info->Controlpoint_of_Element[ele_glo * MAX_NO_CP_ON_ELEMENT + k] * (dim + 1) + i;
				b_glo[i * dim + j] += dR_glo[k * dim + j] * info->Node_Coordinate[id0];
			}
		}

	for (int i = 0; i < dim; i++)
		for (int j = 0; j < dim; j++)
		{
			a[i * dim + j] = 0.0;
			for (int k = 0; k < dim; k++)
				a[i * dim + j] += b_glo[i * dim + k] * a_geo[k * dim + j];
		}
}


// グローバル/ローカルの分岐をまとめたもの
void Make_a_tilde_prime_dispatch(int e, bool islocal, vector<double> &para, double *a, information *info, int crack_dir, double delta)
{
	if (!islocal)
		Make_a_tilde_prime(e, para.data(), a, info, crack_dir, delta);
	else
		Make_a_tilde_prime_for_SSIGA(e, para.data(), a, info, crack_dir, delta);
}


// 亀裂前縁の接線ベクトル(∂x/∂ξ_crack_dir, 未正規化)
void calc_front_tangent(int e, bool islocal, vector<double> &para, vector<double> &tangent, int crack_dir, information *info)
{
	vector<double> b_dummy(info->DIMENSION * MAX_NO_CP_ON_ELEMENT);
	vector<double> jacobian(info->DIMENSION * info->DIMENSION);
	if (!islocal)
		Make_B_component(e, para.data(), b_dummy.data(), info, 2, jacobian.data());
	else
		Make_B_component_for_SSIGA(e, para.data(), b_dummy.data(), info, 2, jacobian.data());

	for (int m = 0; m < info->DIMENSION; m++)
		tangent[m] = jacobian[m * info->DIMENSION + crack_dir];
}


// 前縁の接線・r_dir 側の点から 進展方向(normal)・亀裂面方向・前縁接線方向 を作る
//   coord_c  : 評価点の座標 (r_dir = -1 側)
//   coord_n  : 評価点と同じ前縁位置で r_dir = +1 側の点の座標 (区間中央では少しずれていてもよい)
//   coord_ref: 向き判定用の基準点 (normal · (coord_n - coord_ref) > 0 となるように向きを揃える)
void calc_normal_from_tangent(vector<double> &tangent_raw, vector<double> &coord_c, vector<double> &coord_n, vector<double> &coord_ref,
							  vector<double> &normal, vector<double> &crack_surface_direction, vector<double> &tangent_direction, information *info)
{
	vector<double> vec_e(info->DIMENSION, 0.0);
	for (int m = 0; m < info->DIMENSION; m++)
		vec_e[m] = coord_n[m] - coord_c[m];

	tangent_direction = tangent_raw;
	vector_normalize(tangent_direction.data(), info->DIMENSION);

	// The crack-surface direction uses a direction different from r_dir.
	calc_normalized_cross(crack_surface_direction.data(), tangent_direction.data(), vec_e.data());

	// The propagation direction is orthogonal to the front tangent and the crack-surface direction.
	calc_normalized_cross(normal.data(), tangent_direction.data(), crack_surface_direction.data());
	vector_normalize(normal.data(), info->DIMENSION);

	// Preserve the existing propagation-direction convention.
	double dot = 0.0;
	for (int m = 0; m < info->DIMENSION; m++)
		dot += normal[m] * (coord_n[m] - coord_ref[m]);
	if (dot < 0.0)
		for (int m = 0; m < info->DIMENSION; m++)
			normal[m] *= -1.0;
}

void make_virtual_crack_extension_area(J_point_info &jp, J_info &J, size_t line, int e_on_curve, bool islocal, const double *gauss_point_1d, const double *gauss_w_1d, const int sub_gp_n_1d, information *info)
{
	const int face_n = 2;
	const int dim = info->DIMENSION;

	vector<double> &J_integral_area = jp.J_integral_area;
	vector<vector<double>> &normal = jp.normal;
	vector<vector<double>> &coord = jp.coord;

	double delta = 1.0 / static_cast<double>(J.sub_n);
	double delta_for_jac = delta / static_cast<double>(face_n);

	for (int i = 0; i < J.sub_n; i++)
	{
		// calc para (tilde)
		vector<double> para_c(dim, -1.0);
		vector<double> para_s(dim, -1.0);
		vector<double> para_n(dim, -1.0);
		para_c[J.crack_dir] = ((static_cast<double>(i) + 0.5) * delta) * 2.0 - 1.0;
		para_s[J.crack_dir] = ((static_cast<double>(i) + 0.0) * delta) * 2.0 - 1.0;
		para_n[J.crack_dir] = ((static_cast<double>(i) + 0.0) * delta) * 2.0 - 1.0;
		para_n[J.r_dir] = 1.0;

		vector<double> coord_c(dim, 0.0);
		vector<double> coord_s(dim, 0.0);
		vector<double> coord_n(dim, 0.0);
		calc_coord_from_tilde_para(e_on_curve, islocal, para_c, coord_c, info);
		calc_coord_from_tilde_para(e_on_curve, islocal, para_s, coord_s, info);
		calc_coord_from_tilde_para(e_on_curve, islocal, para_n, coord_n, info);

		for (int m = 0; m < dim; m++)
			coord[line * J.sub_n + i][m] = coord_c[m];

		// calc J_integral_area
		vector<double> jac_mat(dim * dim, 0.0);
		double area = 0.0;
		for (int j = 0; j < face_n; j++)
		{
			for (int k = 0; k < sub_gp_n_1d; k++)
			{
				vector<double> sub_para(para_c);
				double normalized_gp_para = (gauss_point_1d[k] + 1.0) * 0.5; // [0, 1]
				double normalized_para = (static_cast<double>(i) + (normalized_gp_para + static_cast<double>(j)) / static_cast<double>(face_n)) * delta;
				sub_para[J.crack_dir] = normalized_para * 2.0 - 1.0; // [-1, 1]
				Make_a_tilde_prime_dispatch(e_on_curve, islocal, sub_para, jac_mat.data(), info, J.crack_dir, delta_for_jac);

				double jac = 0.0;
				for (int l = 0; l < dim; l++)
					jac += jac_mat[l * dim + J.crack_dir] * jac_mat[l * dim + J.crack_dir];
				jac = sqrt(jac);

				double q = calc_q_1D(gauss_point_1d[k], j);
				area += jac * gauss_w_1d[k] * q;
			}
		}
		J_integral_area[line * J.sub_n + i] = area;

		// normal / crack surface direction / front tangent
		vector<double> tangent_raw(dim, 0.0);
		calc_front_tangent(e_on_curve, islocal, para_c, tangent_raw, J.crack_dir, info);

		vector<double> crack_surface_direction(dim, 0.0);
		vector<double> tangent_direction(dim, 0.0);
		vector<double> &current_normal = normal[line * J.sub_n + i];
		calc_normal_from_tangent(tangent_raw, coord_c, coord_n, coord_s, current_normal, crack_surface_direction, tangent_direction, info);

		// debug normal direction
		#if 0
		cout << "line: " << line << " i: " << i << " normal: ";
		for (int m = 0; m < dim; m++)
			cout << normal[line * J.sub_n + i][m] << "\t";
		cout << endl;
		#endif

		#if defined(INTERACTION_INTEGRAL_METHOD)
		// Use the same directions for the interaction-integral basis.
		for (int m = 0; m < dim; m++)
		{
			jp.Q[line * J.sub_n + i][m][0] = current_normal[m];           // column 0: propagation (x')
			jp.Q[line * J.sub_n + i][m][1] = crack_surface_direction[m];  // column 1: crack surface (y')
			jp.Q[line * J.sub_n + i][m][2] = tangent_direction[m];        // column 2: front tangent (z')
		}
		#endif
	}
}


void make_vertex_coord(vector<int> &vertex_connectivity, vector<J_sampling_point_info> &J_sampling_points, J_info &J, int e_on_curve, bool islocal, int offset, information *info)
{
	const int dim = info->DIMENSION;
	double delta = 1.0 / static_cast<double>(J.sub_n);

	for (int i = 0; i < J.sub_n; i++)
	{
		J_sampling_point_info &point_s = J_sampling_points[vertex_connectivity[offset + i]];
		J_sampling_point_info &point_e = J_sampling_points[vertex_connectivity[offset + i + 1]];

		vector<double> para_c(dim, -1.0);
		vector<double> para_s(dim, -1.0);
		vector<double> para_e(dim, -1.0);
		para_c[J.crack_dir] = ((static_cast<double>(i) + 0.5) * delta) * 2.0 - 1.0;
		para_s[J.crack_dir] = ((static_cast<double>(i) + 0.0) * delta) * 2.0 - 1.0;
		para_e[J.crack_dir] = ((static_cast<double>(i) + 1.0) * delta) * 2.0 - 1.0;

		// r_dir = +1 側の点 (normal の向き判定用)
		vector<double> para_ns(para_s);
		vector<double> para_ne(para_e);
		para_ns[J.r_dir] = 1.0;
		para_ne[J.r_dir] = 1.0;

		vector<double> coord_s(dim, 0.0), coord_e(dim, 0.0), coord_ns(dim, 0.0), coord_ne(dim, 0.0);
		calc_coord_from_tilde_para(e_on_curve, islocal, para_s, coord_s, info);
		calc_coord_from_tilde_para(e_on_curve, islocal, para_e, coord_e, info);
		calc_coord_from_tilde_para(e_on_curve, islocal, para_ns, coord_ns, info);
		calc_coord_from_tilde_para(e_on_curve, islocal, para_ne, coord_ne, info);

		for (int m = 0; m < dim; m++)
		{
			point_s.coord[m] = coord_s[m];
			point_s.coord_n[m] = coord_ns[m];
			point_s.face[1].e = e_on_curve;
			point_s.face[1].para_s[m] = para_s[m];
			point_s.face[1].para_e[m] = para_c[m];
			point_s.end_point = true;

			point_e.coord[m] = coord_e[m];
			point_e.coord_n[m] = coord_ne[m];
			point_e.face[0].e = e_on_curve;
			point_e.face[0].para_s[m] = para_c[m];
			point_e.face[0].para_e[m] = para_e[m];
			point_e.start_point = true;
		}
	}
}

void make_virtual_crack_extension_area_at_vertex(vector<int> &vertex_connectivity, vector<J_sampling_point_info> &J_sampling_points, J_info &J, int offset, const double *gauss_point_1d, const double *gauss_w_1d, const int sub_gp_n_1d, information *info)
{
	const int face_n = 2;
	const int dim = info->DIMENSION;

	for (int i = 0; i < J.sub_n + 1; i++)
	{
		J_sampling_point_info &point = J_sampling_points[vertex_connectivity[offset + i]];

		// 隣の jp_list と共有している頂点は一度だけ計算する
		if (!point.isCalculated)
			point.isCalculated = true;
		else
			continue;

		vector<double> coord_vertex(point.coord);
		vector<double> coord_n(point.coord_n);

		// 前縁の接線: 存在する face 側の端点での接線を使う (2面ある場合は向きを揃えて平均)
		vector<double> tangent_raw(dim, 0.0);
		bool is_first = true;
		for (int j = 0; j < face_n; j++)
		{
			if (!point.start_point && j == 0)
				continue;
			if (!point.end_point && j == 1)
				continue;

			// 頂点側の端: face[0] は para_e, face[1] は para_s
			vector<double> para_vertex = (j == 0) ? point.face[j].para_e : point.face[j].para_s;
			int current_e = point.face[j].e;
			bool current_islocal = (current_e >= info->Total_Element_to_mesh[1]);

			vector<double> t(dim, 0.0);
			calc_front_tangent(current_e, current_islocal, para_vertex, t, J.crack_dir, info);
			vector_normalize(t.data(), dim);

			if (is_first)
			{
				tangent_raw = t;
				is_first = false;
			}
			else
			{
				double d = 0.0;
				for (int m = 0; m < dim; m++)
					d += t[m] * tangent_raw[m];
				double sign = (d < 0.0) ? -1.0 : 1.0;
				for (int m = 0; m < dim; m++)
					tangent_raw[m] += sign * t[m];
			}
		}

		vector<double> crack_surface_direction(dim, 0.0);
		vector<double> tangent_direction(dim, 0.0);
		calc_normal_from_tangent(tangent_raw, coord_vertex, coord_n, coord_vertex, point.normal, crack_surface_direction, tangent_direction, info);

		// calc J_integral_area
		vector<double> jac_mat(dim * dim, 0.0);
		point.J_integral_area = 0.0;
		for (int j = 0; j < face_n; j++)
		{
			if (!point.start_point && j == 0)
				continue;
			if (!point.end_point && j == 1)
				continue;

			// convert para
			double normalized_para_s = (point.face[j].para_s[J.crack_dir] + 1.0) * 0.5; // [0, 1]
			double normalized_para_e = (point.face[j].para_e[J.crack_dir] + 1.0) * 0.5; // [0, 1]

			int current_e = point.face[j].e;
			bool current_islocal = (current_e >= info->Total_Element_to_mesh[1]);
			double a = normalized_para_s;
			double b = normalized_para_e - normalized_para_s;
			double delta_for_jac = b; // dξ'/dζ

			for (int k = 0; k < sub_gp_n_1d; k++)
			{
				vector<double> sub_para(point.face[j].para_s);
				double normalized_gp_para = (gauss_point_1d[k] + 1.0) * 0.5; // [0, 1]
				double normalized_para = a + b * normalized_gp_para;
				sub_para[J.crack_dir] = normalized_para * 2.0 - 1.0; // [-1, 1]
				Make_a_tilde_prime_dispatch(current_e, current_islocal, sub_para, jac_mat.data(), info, J.crack_dir, delta_for_jac);

				double jac = 0.0;
				for (int l = 0; l < dim; l++)
					jac += jac_mat[l * dim + J.crack_dir] * jac_mat[l * dim + J.crack_dir];
				jac = sqrt(jac);

				double q = calc_q_1D(gauss_point_1d[k], j);
				point.J_integral_area += jac * gauss_w_1d[k] * q;
			}
		}

		#if 0
		printf("Vertex point %d: normal = ", vertex_connectivity[offset + i]);
		for (int m = 0; m < dim; m++)
			printf("%.6e ", point.normal[m]);
		printf(" J_integral_area = %.6e\n", point.J_integral_area);
		#endif
	}
}


void J_sub_element(vector<J_sampling_point_info> &J_sampling_points, vector<J_info> &J_list, vector<J_point_info> &jp_list, vector<sub_ele_J> &sub_ele, information *info)
{
	cout << "start J_sub_element" << endl;

	const int face_n = 2;

	vector<double> D_e(D_MATRIX_SIZE * D_MATRIX_SIZE, 0.0);
    for (int i = 0; i < D_MATRIX_SIZE; i++){
        for (int j = 0; j < D_MATRIX_SIZE; j++)
            D_e[i * D_MATRIX_SIZE + j] = info->D[i * D_MATRIX_SIZE + j];
	}

	// init J_val
	for (size_t i = 0; i < jp_list.size(); i++){
		for (size_t j = 0; j < jp_list[i].J_val.size(); j++)
			jp_list[i].J_val[j] = 0.0;
	}
	// init J_sampling_points
	for (size_t i = 0; i < J_sampling_points.size(); i++)
		J_sampling_points[i].J_val = 0.0;

	// xi 方向の積分領域の数 (全 J_list で共通)
	const size_t nd_r = J_list[0].r_domain_n.size();
	#ifdef SQUARE_PATCH
	if (nd_r > 1)
	{
		printf("Error: multiple xi-direction integral domains are not supported with SQUARE_PATCH\n");
		exit(1);
	}
	#endif
	for (size_t i = 0; i < jp_list.size(); i++)
		for (size_t d = 0; d < jp_list[i].J_val_r.size(); d++)
			jp_list[i].J_val_r[d].assign(jp_list[i].J_val_r[d].size(), 0.0);
	for (size_t i = 0; i < J_sampling_points.size(); i++)
		J_sampling_points[i].J_val_r.assign(nd_r, 0.0);

	// init IIM_K_val
	#if defined(INTERACTION_INTEGRAL_METHOD)
	for (size_t i = 0; i < jp_list.size(); i++)
		for (size_t j = 0; j < jp_list[i].IIM_K_val.size(); j++)
			for (size_t k = 0; k < jp_list[i].IIM_K_val[j].size(); k++)
				jp_list[i].IIM_K_val[j][k] = 0.0;
	#endif

	#pragma omp parallel
	{
		// cache J_val
		// [領域番号][jp_list番号][index_J]
		vector<vector<vector<double>>> local_J_val_r(nd_r, vector<vector<double>>(jp_list.size()));
		for (size_t d = 0; d < nd_r; d++)
			for (size_t i = 0; i < jp_list.size(); i++)
				local_J_val_r[d][i].resize(jp_list[i].J_val.size(), 0.0);
		// cache J_sampling_points: [領域番号][頂点番号]
		vector<vector<double>> local_J_val_vertex_r(nd_r, vector<double>(J_sampling_points.size(), 0.0));

		// cache IIM_K_val
		#if defined(INTERACTION_INTEGRAL_METHOD)
		vector<vector<vector<double>>> local_IIM_K_val(jp_list.size());
		for (size_t i = 0; i < jp_list.size(); i++)
			local_IIM_K_val[i].resize(jp_list[i].IIM_K_val.size(), vector<double>(3, 0.0));
		#endif

		#pragma omp for schedule(dynamic) nowait
		for (size_t i = 0; i < sub_ele.size(); i++)
		{
			sub_ele_J &current_sub_ele = sub_ele[i];
			int e = current_sub_ele.e;

			J_point_info &current_jp = jp_list[current_sub_ele.jp_list_index];
			J_info &current_J_list = J_list[current_sub_ele.J_list_index];
			int index_J = current_sub_ele.line * current_J_list.sub_n + current_sub_ele.slice;

			if (index_J < 0 || static_cast<size_t>(index_J) >= current_jp.J_integral_area.size() || static_cast<size_t>(index_J) >= current_jp.normal.size())
			{
				#pragma omp critical
				{
					printf("Error: index_J out of range in calc_J (i=%zu, e=%d, jp=%d, line=%d, slice=%d, sub_n=%d, idx=%d, area_size=%zu, normal_size=%zu)\n",
						i, e, current_sub_ele.jp_list_index, current_sub_ele.line, current_sub_ele.slice, current_J_list.sub_n, index_J,
						current_jp.J_integral_area.size(), current_jp.normal.size());
					fflush(stdout);
				}
				exit(1);
			}

			int index_J_vertex = current_sub_ele.vertex_connectivity_index;

			double delta = 1.0 / (static_cast<double>(current_J_list.sub_n * face_n));

			// この要素の xi 方向の要素番号 (0 始まり, き裂前縁側が 0)
			const int r_idx = info->ENC[e * info->DIMENSION + current_J_list.r_dir];

			for (int j = 0; j < current_sub_ele.gp_num; j++)
			{
				// calc para
				vector<double> disp_grad(info->DIMENSION * info->DIMENSION, 0.0);
				vector<double> strain_trial(D_MATRIX_SIZE, 0.0);
				vector<double> bl(D_MATRIX_SIZE * info->DIMENSION * MAX_NO_CP_ON_ELEMENT, 0.0);
				vector<double> b_disp_grad(info->DIMENSION * info->DIMENSION * MAX_KIEL_SIZE, 0.0);
				vector<double> u(info->DIMENSION * MAX_KIEL_SIZE, 0.0);
				double *para_ptr = current_sub_ele.para_tilde.data() + j * info->DIMENSION;

				Make_B_Linear(e, para_ptr, bl.data(), info);
				{
					vector<double> b(info->DIMENSION * MAX_NO_CP_ON_ELEMENT, 0.0);
					if (e < info->Total_Element_to_mesh[1])
						Make_B_component(e, para_ptr, b.data(), info);
					else
						Make_B_component_for_SSIGA(e, para_ptr, b.data(), info);

					for (int cp = 0; cp < info->No_Control_point_ON_ELEMENT[info->Element_patch[e]]; cp++)
						for (int comp = 0; comp < info->DIMENSION; comp++)
							for (int dir = 0; dir < info->DIMENSION; dir++)
							{
								int offset = comp * info->DIMENSION + dir;
								b_disp_grad[offset * MAX_KIEL_SIZE + cp * info->DIMENSION + comp] = b[dir * MAX_NO_CP_ON_ELEMENT + cp];
							}
				}

				for (int k = 0; k < info->No_Control_point_ON_ELEMENT[info->Element_patch[e]]; k++)
					for (int l = 0; l < info->DIMENSION; l++)
					{
						int id = info->Controlpoint_of_Element[e * MAX_NO_CP_ON_ELEMENT + k] * info->DIMENSION + l;
						u[k * info->DIMENSION + l] = info->disp[id];
					}
				for (int k = 0; k < D_MATRIX_SIZE; k++)
					for (int l = 0; l < info->No_Control_point_ON_ELEMENT[info->Element_patch[e]]; l++)
						for (int m = 0; m < info->DIMENSION; m++)
						{
							strain_trial[k] += bl[k * MAX_KIEL_SIZE + l * info->DIMENSION + m] * u[l * info->DIMENSION + m];
						}
				for (int k = 0; k < info->DIMENSION; k++)
					for (int l = 0; l < info->DIMENSION; l++)
					{
						int offset = l * info->DIMENSION + k;
						for (int m = 0; m < info->No_Control_point_ON_ELEMENT[info->Element_patch[e]] * info->DIMENSION; m++)
							disp_grad[k * info->DIMENSION + l] += u[m] * b_disp_grad[offset * MAX_KIEL_SIZE + m];
					}
				// overlay
				if (Total_mesh > 1 && current_sub_ele.overlay[j])
				{
					// calc opp_para
					double *opp_para_ptr = current_sub_ele.opp_para_tilde.data() + j * info->DIMENSION;
					int overlay_ele = current_sub_ele.overlay_ele[j];
					vector<double> opp_bl(D_MATRIX_SIZE * info->DIMENSION * MAX_NO_CP_ON_ELEMENT, 0.0);
					vector<double> opp_b_disp_grad(info->DIMENSION * info->DIMENSION * MAX_KIEL_SIZE, 0.0);
					vector<double> opp_u(info->DIMENSION * MAX_KIEL_SIZE, 0.0);

					// debug opp_para
					// if (i == 0 && overlay_ele == 306)
					// {
					// 	printf("Debug: sub_ele %zu, gp %d, overlay_ele %d, opp_para: ", i, j, overlay_ele);
					// 	for (int m = 0; m < info->DIMENSION; m++)
					// 		printf("%.6e ", opp_para_ptr[m]);
					// 	printf("\n");
					// 	fflush(stdout);
					// }

					Make_B_Linear(overlay_ele, opp_para_ptr, opp_bl.data(), info);
					{
						vector<double> opp_b(info->DIMENSION * MAX_NO_CP_ON_ELEMENT, 0.0);
						if (overlay_ele < info->Total_Element_to_mesh[1])
							Make_B_component(overlay_ele, opp_para_ptr, opp_b.data(), info);
						else
							Make_B_component_for_SSIGA(overlay_ele, opp_para_ptr, opp_b.data(), info);

						for (int cp = 0; cp < info->No_Control_point_ON_ELEMENT[info->Element_patch[overlay_ele]]; cp++)
							for (int comp = 0; comp < info->DIMENSION; comp++)
								for (int dir = 0; dir < info->DIMENSION; dir++)
								{
									int offset = dir * info->DIMENSION + comp;
									opp_b_disp_grad[offset * MAX_KIEL_SIZE + cp * info->DIMENSION + comp] = opp_b[dir * MAX_NO_CP_ON_ELEMENT + cp];
								}
					}

					for (int k = 0; k < info->No_Control_point_ON_ELEMENT[info->Element_patch[overlay_ele]]; k++)
						for (int l = 0; l < info->DIMENSION; l++)
						{
							int id = info->Controlpoint_of_Element[overlay_ele * MAX_NO_CP_ON_ELEMENT + k] * info->DIMENSION + l;
							opp_u[k * info->DIMENSION + l] = info->disp[id];
						}
					for (int k = 0; k < D_MATRIX_SIZE; k++)
						for (int l = 0; l < info->No_Control_point_ON_ELEMENT[info->Element_patch[overlay_ele]]; l++)
							for (int m = 0; m < info->DIMENSION; m++)
							{
								strain_trial[k] += opp_bl[k * MAX_KIEL_SIZE + l * info->DIMENSION + m] * opp_u[l * info->DIMENSION + m];
							}
					for (int k = 0; k < info->DIMENSION; k++)
						for (int l = 0; l < info->DIMENSION; l++)
						{
							int offset = k * info->DIMENSION + l;
							for (int m = 0; m < info->No_Control_point_ON_ELEMENT[info->Element_patch[overlay_ele]] * info->DIMENSION; m++)
								disp_grad[k * info->DIMENSION + l] += opp_u[m] * opp_b_disp_grad[offset * MAX_KIEL_SIZE + m];
						}
				}

				// if (i == 22)
				// {
				// 	for (int k = 0; k < D_MATRIX_SIZE; k++)
				// 	{
				// 		printf("gp%d: strain_trial[%d] = %.6e\n", j, k, strain_trial[k]);
				// 	}
				// }


				// Calculate trial stresses: {sigma}^trial = [D] * {epsilon}^trial (small deformation)
				vector<double> stress_trial(D_MATRIX_SIZE, 0.0);
				for (int k = 0; k < D_MATRIX_SIZE; k++)
				for (int l = 0; l < D_MATRIX_SIZE; l++)
				stress_trial[k] += D_e[k * D_MATRIX_SIZE + l] * strain_trial[l];
				
				// 使わないかも
				// double equivalent_stress_trial = calc_equivalent_stress(stress_trial.data());

				// update current trial
				current_sub_ele.elastic_strain[j] = strain_trial;
				current_sub_ele.stress[j] = stress_trial;

				#if 0
				// elastoplastic correction (disabled for linear elastic analysis)
				if (equivalent_stress_trial > current_sub_ele.yield_stress[j])
				{
					// Calculate equivalent plastic strain increment
					double equivalent_plastic_strain_increment = calc_equivalent_plastic_strain_increment(equivalent_stress_trial, current_sub_ele.equivalent_plastic_strain[j], current_sub_ele.yield_stress[j], info);

					// Calculate hardening stress increment
					double hardening_stress_increment = get_hardening_stress(current_sub_ele.equivalent_plastic_strain[j] + equivalent_plastic_strain_increment, info) - get_hardening_stress(current_sub_ele.equivalent_plastic_strain[j], info);

					// Calculate trial relative deviatoric stresses
					double current_relative_hydrostatic_stress = (1.0 / 3.0) * (stress_trial[0] + stress_trial[1] + stress_trial[2]);
					for (int k = 0; k < info->DIMENSION; k++)
						stress_trial[k] -= current_relative_hydrostatic_stress;

					// Calculate final elastic strains
					double coef_1 = equivalent_plastic_strain_increment * 1.5 / equivalent_stress_trial;
					for (int k = 0; k < info->DIMENSION; k++)
						current_sub_ele.elastic_strain[j][k] -= coef_1 * stress_trial[k];
					for (int k = info->DIMENSION; k < D_MATRIX_SIZE; k++)
						current_sub_ele.elastic_strain[j][k] -= 2.0 * coef_1 * stress_trial[k];

					// Calculate final yield stress
					current_sub_ele.yield_stress[j] = current_sub_ele.yield_stress[j] + (1.0 - info->kinematic_hardening_fraction) * hardening_stress_increment;

					// Calculate final stresses
					double coef_2 = current_sub_ele.yield_stress[j] / equivalent_stress_trial;
					for (int k = 0; k < D_MATRIX_SIZE; k++)
						current_sub_ele.stress[j][k] = coef_2 * stress_trial[k];
					for (int k = 0; k < info->DIMENSION; k++)
						current_sub_ele.stress[j][k] += current_relative_hydrostatic_stress;

					// update equivalent plastic strain
					current_sub_ele.equivalent_plastic_strain[j] += equivalent_plastic_strain_increment;
				}
				#endif

				// W (single-step energy density)
				double W = 0.0;
				for (int k = 0; k < D_MATRIX_SIZE; k++)
					W += 0.5 * stress_trial[k] * strain_trial[k];

				// (∂q/∂x_i) = ∂q/∂ξ^ * ∂ξ^/∂ξ * ∂ξ/∂x_i
				vector<double> a_inv(info->DIMENSION * info->DIMENSION, 0.0);

				double jac;
				if (e < info->Total_Element_to_mesh[1])
				{
					jac = Make_a_q(e, para_ptr, a_inv.data(), info, current_J_list.crack_dir, delta, true);
					Make_a_q(e, para_ptr, a_inv.data(), info, current_J_list.crack_dir, 0.0, false);
				}
				else
				{
					jac = Make_a_q_for_SSIGA(e, para_ptr, a_inv.data(), info, current_J_list.crack_dir, delta, true);
					Make_a_q_for_SSIGA(e, para_ptr, a_inv.data(), info, current_J_list.crack_dir, 0.0, false);
				}

				// xi 方向の積分領域ごとの q の勾配 (a_inv, jac は領域に依らない)
				vector<vector<double>> q_grad_list(nd_r, vector<double>(info->DIMENSION, 0.0));
				vector<vector<double>> q_grad_vertex_list(nd_r, vector<double>(info->DIMENSION, 0.0));
				for (size_t d = 0; d < nd_r; d++)
				{
					const int r_n = current_J_list.r_domain_n[d];
					if (r_idx >= r_n) // この領域の外側 (q = 0)
						continue;

					vector<double> q_xitildei(info->DIMENSION, 0.0);
					vector<double> q_xitildei_vertex(info->DIMENSION, 0.0);

					#ifndef SQUARE_PATCH
					calc_q_gradient_r(e, para_ptr, current_sub_ele.slice, current_sub_ele.face, current_J_list, q_xitildei, current_sub_ele.face_for_vertex, q_xitildei_vertex, info, r_n);
					#else
					calc_q_gradient_square_patch(e, para_ptr, current_sub_ele.slice, current_sub_ele.face, current_J_list, q_xitildei, current_sub_ele.face_for_vertex, q_xitildei_vertex, info);
					#endif

					for (int k = 0; k < info->DIMENSION; k++)
						for (int l = 0; l < info->DIMENSION; l++)
						{
							q_grad_list[d][k] += q_xitildei[l] * a_inv[l * info->DIMENSION + k];
							q_grad_vertex_list[d][k] += q_xitildei_vertex[l] * a_inv[l * info->DIMENSION + k];
						}
				}

				if (fabs(current_jp.J_integral_area[index_J]) < 1.0e-30)
				{
					#pragma omp critical
					{
						printf("Error: J_integral_area is zero (i=%zu, e=%d, jp=%d, idx=%d, val=%.3e)\n",
							i, e, current_sub_ele.jp_list_index, index_J, current_jp.J_integral_area[index_J]);
						fflush(stdout);
					}
					exit(1);
				}
				if (fabs(J_sampling_points[index_J_vertex].J_integral_area) < 1.0e-30)
				{
					#pragma omp critical
					{
						printf("Error: vertex J_integral_area is zero (i=%zu, e=%d, vertex=%d, val=%.3e)\n",
							i, e, index_J_vertex, J_sampling_points[index_J_vertex].J_integral_area);
						fflush(stdout);
					}
					exit(1);
				}
				double coef = current_sub_ele.w[j] * jac / current_jp.J_integral_area[index_J];
				double coef_vertex = current_sub_ele.w[j] * jac / J_sampling_points[index_J_vertex].J_integral_area;

				vector<double> W_I(info->DIMENSION * info->DIMENSION, 0.0);
				for (int k = 0; k < info->DIMENSION; k++)
					W_I[k * info->DIMENSION + k] = W;
	
				vector<double> stress_tensor(info->DIMENSION * info->DIMENSION, 0.0);
				stress_tensor[0] = current_sub_ele.stress[j][0];
				stress_tensor[1] = current_sub_ele.stress[j][3];
				stress_tensor[2] = current_sub_ele.stress[j][5];
				stress_tensor[3] = current_sub_ele.stress[j][3];
				stress_tensor[4] = current_sub_ele.stress[j][1];
				stress_tensor[5] = current_sub_ele.stress[j][4];
				stress_tensor[6] = current_sub_ele.stress[j][5];
				stress_tensor[7] = current_sub_ele.stress[j][4];
				stress_tensor[8] = current_sub_ele.stress[j][2];
	
				vector<double> stress_disp_grad(info->DIMENSION * info->DIMENSION, 0.0);
				for (int k = 0; k < info->DIMENSION; k++)
					for (int l = 0; l < info->DIMENSION; l++)
						for (int m = 0; m < info->DIMENSION; m++)
						{
							stress_disp_grad[k * info->DIMENSION + l] += stress_tensor[k * info->DIMENSION + m] * disp_grad[l * info->DIMENSION + m];
						}

				// 領域ごとに J を積算
				for (size_t d = 0; d < nd_r; d++)
				{
					if (r_idx >= current_J_list.r_domain_n[d]) // この領域の外側
						continue;

					const vector<double> &q_grad_d = q_grad_list[d];
					const vector<double> &q_grad_vertex_d = q_grad_vertex_list[d];

					vector<double> J_int(info->DIMENSION, 0.0);
					vector<double> J_int_vertex(info->DIMENSION, 0.0);
					for (int k = 0; k < info->DIMENSION; k++)
						for (int l = 0; l < info->DIMENSION; l++)
						{
							J_int[k] += (stress_disp_grad[l * info->DIMENSION + k] - W_I[k * info->DIMENSION + l]) * q_grad_d[l] * coef;
							J_int_vertex[k] += (stress_disp_grad[l * info->DIMENSION + k] - W_I[k * info->DIMENSION + l]) * q_grad_vertex_d[l] * coef_vertex;
						}

					for (int k = 0; k < info->DIMENSION; k++)
					{
						double val = J_int[k] * current_jp.normal[index_J][k];
						local_J_val_r[d][current_sub_ele.jp_list_index][index_J] += val;

						double val_vertex = J_int_vertex[k] * J_sampling_points[index_J_vertex].normal[k];
						local_J_val_vertex_r[d][index_J_vertex] += val_vertex;
					}
				}

				// 相互積分法 (INTERACTION_INTEGRAL_METHOD) は最大の積分領域のみで計算する
				#if defined(INTERACTION_INTEGRAL_METHOD)
				const vector<double> &q_grad = q_grad_list.back();
				#endif

				// interaction integral method
				#if defined(INTERACTION_INTEGRAL_METHOD)
				const int index_J_sub = index_J;
				const vector<vector<double>> &normal = current_jp.normal;
				const double normal_projection_sign = 1.0;
				vector<double> aux_W_I(info->DIMENSION * info->DIMENSION, 0.0);
				vector<double> aux_disp_grad(info->DIMENSION * info->DIMENSION, 0.0);
				vector<double> aux_strain_tensor(info->DIMENSION * info->DIMENSION, 0.0);
				vector<double> aux_stress_tensor(info->DIMENSION * info->DIMENSION, 0.0);

				vector<double> strain_tensor(info->DIMENSION * info->DIMENSION, 0.0);
				strain_tensor[0] = current_sub_ele.elastic_strain[j][0];
				strain_tensor[1] = 0.5 * current_sub_ele.elastic_strain[j][3];
				strain_tensor[2] = 0.5 * current_sub_ele.elastic_strain[j][5];
				strain_tensor[3] = 0.5 * current_sub_ele.elastic_strain[j][3];
				strain_tensor[4] = current_sub_ele.elastic_strain[j][1];
				strain_tensor[5] = 0.5 * current_sub_ele.elastic_strain[j][4];
				strain_tensor[6] = 0.5 * current_sub_ele.elastic_strain[j][5];
				strain_tensor[7] = 0.5 * current_sub_ele.elastic_strain[j][4];
				strain_tensor[8] = current_sub_ele.elastic_strain[j][2];

				const double *coord = jp_list[current_sub_ele.jp_list_index].coord[index_J_sub].data();
				const double *current_sub_ele_coord = &current_sub_ele.coord[j * info->DIMENSION];
				const vector<vector<vector<double>>> &Q = jp_list[current_sub_ele.jp_list_index].Q;

				// calc three K modes
				double r = 0.0, theta = 0.0;

				calc_polar_coord_for_auxiliary_fields(r, theta, Q[index_J_sub], coord, current_sub_ele_coord);
				for (int k = 0; k < 3; k++)
				{
					// calc aux stress tensor and aux disp grad for mode k
					calc_auxiliary_fields(aux_disp_grad, aux_strain_tensor, aux_stress_tensor, &r, &theta, Q[index_J_sub], k, D_e);

					// aux W_I
					double aux_W = 0.0;
					for (int l = 0; l < info->DIMENSION * info->DIMENSION; l++)
						aux_W += 0.5 * (aux_stress_tensor[l] * strain_tensor[l] + stress_tensor[l] * aux_strain_tensor[l]);
					for (int l = 0; l < info->DIMENSION; l++)
						aux_W_I[l * info->DIMENSION + l] = aux_W;

					// second term: aux_stress_tensor * disp_grad
					vector<double> aux_stress_disp_grad(info->DIMENSION * info->DIMENSION, 0.0);
					for (int kdir = 0; kdir < info->DIMENSION; kdir++)
						for (int ldir = 0; ldir < info->DIMENSION; ldir++)
							for (int mcomp = 0; mcomp < info->DIMENSION; mcomp++)
							{
								// aux_stress_disp_grad[kdir * info->DIMENSION + ldir] += aux_stress_tensor[kdir * info->DIMENSION + mcomp] * disp_grad[mcomp * info->DIMENSION + ldir];
								aux_stress_disp_grad[kdir * info->DIMENSION + ldir] += aux_stress_tensor[kdir * info->DIMENSION + mcomp] * disp_grad[ldir * info->DIMENSION + mcomp];
							}

					// third term: stress_tensor * aux_disp_grad
					vector<double> stress_aux_disp_grad(info->DIMENSION * info->DIMENSION, 0.0);
					for (int kdir = 0; kdir < info->DIMENSION; kdir++)
						for (int ldir = 0; ldir < info->DIMENSION; ldir++)
							for (int mcomp = 0; mcomp < info->DIMENSION; mcomp++)
							{
								// stress_aux_disp_grad[kdir * info->DIMENSION + ldir] += stress_tensor[kdir * info->DIMENSION + mcomp] * aux_disp_grad[mcomp * info->DIMENSION + ldir];
								stress_aux_disp_grad[kdir * info->DIMENSION + ldir] += stress_tensor[kdir * info->DIMENSION + mcomp] * aux_disp_grad[ldir * info->DIMENSION + mcomp];
							}

					vector<double> IIM_int(info->DIMENSION, 0.0);
					for (int l = 0; l < info->DIMENSION; l++)
						for (int m = 0; m < info->DIMENSION; m++)
						{
							IIM_int[l] += (stress_aux_disp_grad[m * info->DIMENSION + l] + aux_stress_disp_grad[m * info->DIMENSION + l] - aux_W_I[l * info->DIMENSION + m]) * q_grad[m] * coef;
						}

					// add to IIM_K_val
					for (int l = 0; l < info->DIMENSION; l++)
					{
						double val = IIM_int[l] * normal[index_J_sub][l] * normal_projection_sign;
						local_IIM_K_val[current_sub_ele.jp_list_index][index_J_sub][k] += val;
					}
				}
				#endif
			}
		}
		#pragma omp critical (J_val_merge_lock)
		{
			for (size_t d = 0; d < nd_r; d++)
			{
				for (size_t i = 0; i < jp_list.size(); i++)
					for (size_t j = 0; j < jp_list[i].J_val_r[d].size(); j++)
						jp_list[i].J_val_r[d][j] += local_J_val_r[d][i][j];
				for (size_t i = 0; i < local_J_val_vertex_r[d].size(); i++)
					J_sampling_points[i].J_val_r[d] += local_J_val_vertex_r[d][i];
			}
			
			#if defined(INTERACTION_INTEGRAL_METHOD)
			for (size_t i = 0; i < jp_list.size(); i++)
				for (size_t j = 0; j < jp_list[i].IIM_K_val.size(); j++)
					for (size_t k = 0; k < jp_list[i].IIM_K_val[j].size(); k++)
						jp_list[i].IIM_K_val[j][k] += local_IIM_K_val[i][j][k];
			#endif
		}
	}

	// J_val / J_sampling_points.J_val は最大の積分領域の値とする (従来の出力・参照との互換)
	for (size_t i = 0; i < jp_list.size(); i++)
		for (size_t j = 0; j < jp_list[i].J_val.size(); j++)
			jp_list[i].J_val[j] = jp_list[i].J_val_r.back()[j];
	for (size_t i = 0; i < J_sampling_points.size(); i++)
		J_sampling_points[i].J_val = J_sampling_points[i].J_val_r.back();
}


void normal_vector(J_info &J, double *para, int e, J_point_info &jp, vector<vector<double>> &normal, information *info)
{
	// calc by adopting cross product for tangent vectors
	vector<vector<double>> tangent_vector(2, vector<double>(info->DIMENSION, 0.0));

	double para_on_curve[MAX_DIMENSION];
	for (int i = 0; i < info->DIMENSION; i++)
	{
		if (i != J.crack_dir)
		{
			// para_on_curve[i] = -1.0;
			para_on_curve[i] = -0.99; // -1.0だと亀裂先端の要素では縮退されていて法線ベクトルを求められない
		}
		else
		{
			para_on_curve[i] = para[i];
			// para_on_curve[i] = 0.0;
		}
	}

	vector<double> a(info->DIMENSION * info->DIMENSION, 0.0);
	// Make_a(e, para, a.data(), info); // 要修正かも！！亀裂先端の要素では縮退されていてこの方法では法線ベクトルを求められていない
	Make_a(e /*e_on_curve*/, para_on_curve, a.data(), info); // 要修正かも！！亀裂先端の要素では縮退されていてこの方法では法線ベクトルを求められていない
	// Make_a(e+1 /*e_on_curve*/, para_on_curve, a.data(), info); // 要修正かも！！亀裂先端の要素では縮退されていてこの方法では法線ベクトルを求められていない
	for (int i = 0; i < 2; i++)
		for (int j = 0; j < info->DIMENSION; j++)
			tangent_vector[i][j] = a[jp.tangent_dir[i] * info->DIMENSION + j];

	vector<double> temp_normal(info->DIMENSION, 0.0);
	vector_normalize(tangent_vector[0].data(), info->DIMENSION);
	vector_normalize(tangent_vector[1].data(), info->DIMENSION);
	calc_normalized_cross(temp_normal.data(), tangent_vector[0].data(), tangent_vector[1].data());

	for (int i = 0; i < info->DIMENSION; i++)
	{
		// normal[i][0] = temp_normal[i];
		// normal[i][1] = tangent_vector[0][i];
		// normal[i][2] = tangent_vector[1][i];
		normal[i][0] = temp_normal[i];
		normal[i][1] = tangent_vector[1][i];
		normal[i][2] = - tangent_vector[0][i];
	}

	// debug output
	#if 1
	printf("normal vector for element %d:\n", e);
	printf("para: ");
	for (int i = 0; i < info->DIMENSION; i++)
		printf("%e ", para[i]);
	printf("\n");
	for (int i = 0; i < info->DIMENSION; i++)
	{
		for (int j = 0; j < info->DIMENSION; j++)
			printf("%e ", normal[i][j]);
		printf("\n");
	}
	exit(0);
	#endif
}


bool calc_normalized_cross(double *cross, double *a, double *b)
{
	cross[0] = a[1] * b[2] - a[2] * b[1];
	cross[1] = a[2] * b[0] - a[0] * b[2];
	cross[2] = a[0] * b[1] - a[1] * b[0];

	double norm = 0.0;
	for (int i = 0; i < 3; i++)
		norm += cross[i] * cross[i];
	norm = sqrt(norm);

	if (norm > MERGE_ERROR)
	{
		for (int i = 0; i < 3; i++)
			cross[i] /= norm;
		return true;
	}

	return false; // if a and b are parallel, return false
}


void vector_normalize(double *vec, int dim)
{
	double norm = 0.0;
	for (int i = 0; i < dim; i++)
		norm += vec[i] * vec[i];
	norm = sqrt(norm);
	if (norm > MERGE_ERROR) // avoid division by zero
	{
		for (int i = 0; i < dim; i++)
			vec[i] /= norm;
	}
	else
	{
		for (int i = 0; i < dim; i++)
			vec[i] = 0.0; // if norm is zero, set vector to zero
	}
}

// 従来の関数: xi 方向は最大の積分領域 (パッチ全体)
void calc_q_gradient(int e, double *tilde_coord, int line, int face, J_info &J_list, vector<double> &q_grad, int face_for_vertex, vector<double> &q_grad_vertex, information *info)
{
	calc_q_gradient_r(e, tilde_coord, line, face, J_list, q_grad, face_for_vertex, q_grad_vertex, info, -1);
}

// r_n: 積分領域の xi (r_dir) 方向の要素数 (先頭 = き裂前縁側から数える)。r_n <= 0 のときはパッチ全体
void calc_q_gradient_r(int e, double *tilde_coord, int line, int face, J_info &J_list, vector<double> &q_grad, int face_for_vertex, vector<double> &q_grad_vertex, information *info, int r_n)
{
	int r_dir = J_list.r_dir;
	int crack_dir = J_list.crack_dir;
	int patch = J_list.p;
	double *knot_ptr_r_dir = &info->Position_Knots[info->Total_Knot_to_patch_dim[patch * info->DIMENSION + r_dir] + info->Order[patch * info->DIMENSION + r_dir]];
	double *knot_ptr_crack_dir = &info->Position_Knots[info->Total_Knot_to_patch_dim[patch * info->DIMENSION + crack_dir] + info->Order[patch * info->DIMENSION + crack_dir]];

	vector<double> natural_coord(2, 0.0);

	// r_dir natural coord
	int current_knot_r_dir = info->ENC[e * info->DIMENSION + r_dir];
	natural_coord[0] = knot_ptr_r_dir[current_knot_r_dir] + 0.5 * (tilde_coord[r_dir] + 1.0) * (knot_ptr_r_dir[current_knot_r_dir + 1] - knot_ptr_r_dir[current_knot_r_dir]);
	if (fabs(natural_coord[0] - knot_ptr_r_dir[current_knot_r_dir]) < MERGE_ERROR)
		natural_coord[0] = knot_ptr_r_dir[current_knot_r_dir];
	else if (fabs(natural_coord[0] - knot_ptr_r_dir[current_knot_r_dir + 1]) < MERGE_ERROR)
		natural_coord[0] = knot_ptr_r_dir[current_knot_r_dir + 1];

	// crack_dir natural coord
	int current_knot_crack_dir = info->ENC[e * info->DIMENSION + crack_dir];
	natural_coord[1] = knot_ptr_crack_dir[current_knot_crack_dir] + 0.5 * (tilde_coord[crack_dir] + 1.0) * (knot_ptr_crack_dir[current_knot_crack_dir + 1] - knot_ptr_crack_dir[current_knot_crack_dir]);
	if (fabs(natural_coord[1] - knot_ptr_crack_dir[current_knot_crack_dir]) < MERGE_ERROR)
		natural_coord[1] = knot_ptr_crack_dir[current_knot_crack_dir];
	else if (fabs(natural_coord[1] - knot_ptr_crack_dir[current_knot_crack_dir + 1]) < MERGE_ERROR)
		natural_coord[1] = knot_ptr_crack_dir[current_knot_crack_dir + 1];

	// cout << "natural_coord: " << natural_coord[0] << " " << natural_coord[1] << endl;

	vector<double> r_coord(2, 0.0);
	vector<double> crack_coord(2, 0.0);

	// r_coord
	int ele_n_r_dir = info->No_Control_point[patch * info->DIMENSION + r_dir] - info->Order[patch * info->DIMENSION + r_dir];
	r_coord[0] = knot_ptr_r_dir[0];
	// 積分領域の xi 方向の外縁 (ここで q = 0)。r_n 要素分
	const int r_n_domain = (r_n > 0) ? r_n : ele_n_r_dir;
	r_coord[1] = knot_ptr_r_dir[r_n_domain];

	// crack_coord
	// cout << "tilde_coord[crack_dir]: " << tilde_coord[crack_dir] << endl;
	double delta = (knot_ptr_crack_dir[current_knot_crack_dir + 1] - knot_ptr_crack_dir[current_knot_crack_dir]) / static_cast<double>(J_list.sub_n);
	vector<double> temp(2, 0.0);
	temp[0] = knot_ptr_crack_dir[current_knot_crack_dir] + delta * line;
	temp[1] = knot_ptr_crack_dir[current_knot_crack_dir] + delta * (line + 1);
	if (face == 1)
	{
		crack_coord[0] = 0.5 * (temp[0] + temp[1]);
		crack_coord[1] = temp[1];
	}
	else
	{
		crack_coord[0] = 0.5 * (temp[0] + temp[1]);
		crack_coord[1] = temp[0];
	}

	// cout << "r_coord: " << r_coord[0] << " " << r_coord[1] << endl;
	// cout << "crack_coord: " << crack_coord[0] << " " << crack_coord[1] << endl;

	// init
	for (int i = 0; i < info->DIMENSION; i++)
		q_grad[i] = 0.0;

	// r direction
	q_grad[r_dir] = (-1.0 / (r_coord[1] - r_coord[0])) * (1.0 - (natural_coord[1] - crack_coord[0]) / (crack_coord[1] - crack_coord[0]));
	// q_grad[crack_dir] = (-1.0 / (r_coord[1] - r_coord[0])) * (1.0 - (natural_coord[1] - crack_coord[0]) / (crack_coord[1] - crack_coord[0]));
	// q_grad[r_dir] = coef[0] * (-1.0 / (r_coord[1] - r_coord[0])) * (1.0 - (natural_coord[1] - crack_coord[0]) / (crack_coord[1] - crack_coord[0]));
	// q_grad[crack_dir] = coef[0] * (-1.0 / (r_coord[1] - r_coord[0])) * (1.0 - (natural_coord[1] - crack_coord[0]) / (crack_coord[1] - crack_coord[0]));
	// q_grad[r_dir] = (-1.0 / (r_coord[1] - r_coord[0])) * (1.0 - (natural_coord[1] - crack_coord[0]) / (crack_coord[1] - crack_coord[0]));

	// crack direction
	q_grad[crack_dir] = (-1.0 / (crack_coord[1] - crack_coord[0])) * (1.0 - (natural_coord[0] - r_coord[0]) / (r_coord[1] - r_coord[0]));
	// q_grad[r_dir] = (-1.0 / (crack_coord[1] - crack_coord[0])) * (1.0 - (natural_coord[0] - r_coord[0]) / (r_coord[1] - r_coord[0]));
	// q_grad[crack_dir] = coef[1] * (-1.0 / (crack_coord[1] - crack_coord[0])) * (1.0 - (natural_coord[0] - r_coord[0]) / (r_coord[1] - r_coord[0]));;
	// q_grad[r_dir] = coef[1] * (-1.0 / (crack_coord[1] - crack_coord[0])) * (1.0 - (natural_coord[0] - r_coord[0]) / (r_coord[1] - r_coord[0]));;
	// q_grad[crack_dir] = (-1.0 / (crack_coord[1] - crack_coord[0])) * (1.0 - (natural_coord[0] - r_coord[0]) / (r_coord[1] - r_coord[0]));;

	// cout << "r_dir: " << r_dir << " crack_dir: " << crack_dir << " q_grad " << q_grad[0] << " " << q_grad[1] << " " << q_grad[2] << endl;
	// exit(0);

	double crack_ratio = (natural_coord[1] - crack_coord[0]) / (crack_coord[1] - crack_coord[0]);
	double r_ratio = (natural_coord[0] - r_coord[0]) / (r_coord[1] - r_coord[0]);
	if (crack_ratio < -MERGE_ERROR || crack_ratio > 1.0 + MERGE_ERROR || r_ratio < -MERGE_ERROR || r_ratio > 1.0 + MERGE_ERROR)
	{
		printf("Error: invalid gradient range in calc_q_gradient\n");
		printf("  crack_ratio=%.10e r_ratio=%.10e line=%d face=%d\n", crack_ratio, r_ratio, line, face);
		exit(0);
	}

	// vertex sampling points
	// 頂点の q は、頂点で 1、区間中央で 0 となる帽子関数 (face_for_vertex: 0 -> 区間終端の頂点, 1 -> 区間始端の頂点)
	if (face_for_vertex == 0)
	{
		crack_coord[0] = 0.5 * (temp[0] + temp[1]);
		crack_coord[1] = temp[1];
	}
	else
	{
		crack_coord[0] = 0.5 * (temp[0] + temp[1]);
		crack_coord[1] = temp[0];
	}

	q_grad_vertex[r_dir] = (-1.0 / (r_coord[1] - r_coord[0])) * (natural_coord[1] - crack_coord[0]) / (crack_coord[1] - crack_coord[0]);
	q_grad_vertex[crack_dir] = (1.0 / (crack_coord[1] - crack_coord[0])) * (1.0 - (natural_coord[0] - r_coord[0]) / (r_coord[1] - r_coord[0]));
}

void calc_q_gradient_square_patch(int e, double *tilde_coord, int line, int face, J_info &J_list, vector<double> &q_grad, int face_for_vertex, vector<double> &q_grad_vertex, information *info)
{
	int quadrant = J_list.quadrant;

	int r1_dir = J_list.r_dir;
	int crack_dir = J_list.crack_dir;
	int patch = J_list.p;
	double *knot_ptr_r1_dir = &info->Position_Knots[info->Total_Knot_to_patch_dim[patch * info->DIMENSION + r1_dir] + info->Order[patch * info->DIMENSION + r1_dir]];
	double *knot_ptr_crack_dir = &info->Position_Knots[info->Total_Knot_to_patch_dim[patch * info->DIMENSION + crack_dir] + info->Order[patch * info->DIMENSION + crack_dir]];

	// r2 direction
	int r2_dir = -1;
	double *knot_ptr_r2_dir = nullptr;
	for (int i = 0; i < info->DIMENSION; i++)
		if (i != r1_dir && i != crack_dir)
		{
			r2_dir = i;
			knot_ptr_r2_dir = &info->Position_Knots[info->Total_Knot_to_patch_dim[patch * info->DIMENSION + r2_dir] + info->Order[patch * info->DIMENSION + r2_dir]];
			break;
		}

	vector<double> natural_coord(3, 0.0);

	// r1_dir natural coord
	int current_knot_r1_dir = info->ENC[e * info->DIMENSION + r1_dir];
	natural_coord[0] = knot_ptr_r1_dir[current_knot_r1_dir] + 0.5 * (tilde_coord[r1_dir] + 1.0) * (knot_ptr_r1_dir[current_knot_r1_dir + 1] - knot_ptr_r1_dir[current_knot_r1_dir]);
	if (fabs(natural_coord[0] - knot_ptr_r1_dir[current_knot_r1_dir]) < MERGE_ERROR)
		natural_coord[0] = knot_ptr_r1_dir[current_knot_r1_dir];
	else if (fabs(natural_coord[0] - knot_ptr_r1_dir[current_knot_r1_dir + 1]) < MERGE_ERROR)
		natural_coord[0] = knot_ptr_r1_dir[current_knot_r1_dir + 1];

	// crack_dir natural coord
	int current_knot_crack_dir = info->ENC[e * info->DIMENSION + crack_dir];
	natural_coord[1] = knot_ptr_crack_dir[current_knot_crack_dir] + 0.5 * (tilde_coord[crack_dir] + 1.0) * (knot_ptr_crack_dir[current_knot_crack_dir + 1] - knot_ptr_crack_dir[current_knot_crack_dir]);
	if (fabs(natural_coord[1] - knot_ptr_crack_dir[current_knot_crack_dir]) < MERGE_ERROR)
		natural_coord[1] = knot_ptr_crack_dir[current_knot_crack_dir];
	else if (fabs(natural_coord[1] - knot_ptr_crack_dir[current_knot_crack_dir + 1]) < MERGE_ERROR)
		natural_coord[1] = knot_ptr_crack_dir[current_knot_crack_dir + 1];

	// r2_dir natural coord
	int current_knot_r2_dir = info->ENC[e * info->DIMENSION + r2_dir];
	natural_coord[2] = knot_ptr_r2_dir[current_knot_r2_dir] + 0.5 * (tilde_coord[r2_dir] + 1.0) * (knot_ptr_r2_dir[current_knot_r2_dir + 1] - knot_ptr_r2_dir[current_knot_r2_dir]);
	if (fabs(natural_coord[2] - knot_ptr_r2_dir[current_knot_r2_dir]) < MERGE_ERROR)
		natural_coord[2] = knot_ptr_r2_dir[current_knot_r2_dir];
	else if (fabs(natural_coord[2] - knot_ptr_r2_dir[current_knot_r2_dir + 1]) < MERGE_ERROR)
		natural_coord[2] = knot_ptr_r2_dir[current_knot_r2_dir + 1];

	vector<double> coef_vec(info->DIMENSION, 1.0);
	if (quadrant == 1)
	{
		natural_coord[0] = natural_coord[0]; // r1_dir
		natural_coord[1] = natural_coord[1]; // crack_dir
		natural_coord[2] = natural_coord[2]; // r2_dir
	}
	else if (quadrant == 2)
	{
		coef_vec[r1_dir] = -1.0;
		natural_coord[0] = knot_ptr_r1_dir[info->No_Control_point[patch * info->DIMENSION + r1_dir] - info->Order[patch * info->DIMENSION + r1_dir]] - natural_coord[0]; // r1_dir
		natural_coord[1] = natural_coord[1]; // crack_dir
		natural_coord[2] = natural_coord[2]; // r2_dir
	}
	else if (quadrant == 3)
	{
		coef_vec[r1_dir] = -1.0;
		coef_vec[r2_dir] = -1.0;
		natural_coord[0] = knot_ptr_r1_dir[info->No_Control_point[patch * info->DIMENSION + r1_dir] - info->Order[patch * info->DIMENSION + r1_dir]] - natural_coord[0]; // r1_dir
		natural_coord[1] = natural_coord[1]; // crack_dir
		natural_coord[2] = knot_ptr_r2_dir[info->No_Control_point[patch * info->DIMENSION + r2_dir] - info->Order[patch * info->DIMENSION + r2_dir]] - natural_coord[2]; // r2_dir
	}
	else if (quadrant == 4)
	{
		coef_vec[r2_dir] = -1.0;
		natural_coord[0] = natural_coord[0]; // r1_dir
		natural_coord[1] = natural_coord[1]; // crack_dir
		natural_coord[2] = knot_ptr_r2_dir[info->No_Control_point[patch * info->DIMENSION + r2_dir] - info->Order[patch * info->DIMENSION + r2_dir]] - natural_coord[2]; // r2_dir
	}

	// cout << "natural_coord: " << natural_coord[0] << " " << natural_coord[1] << endl;

	vector<double> r1_coord(2, 0.0);
	vector<double> crack_coord(2, 0.0);
	vector<double> r2_coord(2, 0.0);

	// r1_coord
	int ele_n_r1_dir = info->No_Control_point[patch * info->DIMENSION + r1_dir] - info->Order[patch * info->DIMENSION + r1_dir];
	r1_coord[0] = knot_ptr_r1_dir[0];
	r1_coord[1] = knot_ptr_r1_dir[ele_n_r1_dir];

	// crack_coord
	// cout << "tilde_coord[crack_dir]: " << tilde_coord[crack_dir] << endl;
	double delta = (knot_ptr_crack_dir[current_knot_crack_dir + 1] - knot_ptr_crack_dir[current_knot_crack_dir]) / static_cast<double>(J_list.sub_n);
	vector<double> temp(2, 0.0);
	temp[0] = knot_ptr_crack_dir[current_knot_crack_dir] + delta * line;
	temp[1] = knot_ptr_crack_dir[current_knot_crack_dir] + delta * (line + 1);
	if (face == 1)
	{
		crack_coord[0] = 0.5 * (temp[0] + temp[1]);
		crack_coord[1] = temp[1];
	}
	else
	{
		crack_coord[0] = 0.5 * (temp[0] + temp[1]);
		crack_coord[1] = temp[0];
	}

	// r2_coord
	int ele_n_r2_dir = info->No_Control_point[patch * info->DIMENSION + r2_dir] - info->Order[patch * info->DIMENSION + r2_dir];
	r2_coord[0] = knot_ptr_r2_dir[0];
	r2_coord[1] = knot_ptr_r2_dir[ele_n_r2_dir];

	// cout << "r1_coord: " << r1_coord[0] << " " << r1_coord[1] << endl;
	// cout << "r2_coord: " << r2_coord[0] << " " << r2_coord[1] << endl;
	// cout << "crack_coord: " << crack_coord[0] << " " << crack_coord[1] << endl;

	// init
	for (int i = 0; i < info->DIMENSION; i++)
		q_grad[i] = 0.0;

	// r direction
	q_grad[r1_dir] = (-1.0 / (r1_coord[1] - r1_coord[0])) * (1.0 - (natural_coord[1] - crack_coord[0]) / (crack_coord[1] - crack_coord[0])) * (1.0 - (natural_coord[2] - r2_coord[0]) / (r2_coord[1] - r2_coord[0]));

	// crack direction
	q_grad[crack_dir] = (1.0 - (natural_coord[0] - r1_coord[0]) / (r1_coord[1] - r1_coord[0])) * (-1.0 / (crack_coord[1] - crack_coord[0])) * (1.0 - (natural_coord[2] - r2_coord[0]) / (r2_coord[1] - r2_coord[0]));

	// r2 direction
	q_grad[r2_dir] = (1.0 - (natural_coord[0] - r1_coord[0]) / (r1_coord[1] - r1_coord[0])) * (1.0 - (natural_coord[1] - crack_coord[0]) / (crack_coord[1] - crack_coord[0])) * (-1.0 / (r2_coord[1] - r2_coord[0]));

	for (int i = 0; i < info->DIMENSION; i++)
		q_grad[i] *= coef_vec[i];

	// vertex sampling points
	if (face_for_vertex == 0)
	{
		crack_coord[0] = 0.5 * (temp[0] + temp[1]);
		crack_coord[1] = temp[1];
	}
	else
	{
		crack_coord[0] = 0.5 * (temp[0] + temp[1]);
		crack_coord[1] = temp[0];
	}

	for (int i = 0; i < info->DIMENSION; i++)
		q_grad_vertex[i] = 0.0;

	// r direction
	q_grad_vertex[r1_dir] = (-1.0 / (r1_coord[1] - r1_coord[0])) * (natural_coord[1] - crack_coord[0]) / (crack_coord[1] - crack_coord[0]) * (1.0 - (natural_coord[2] - r2_coord[0]) / (r2_coord[1] - r2_coord[0]));

	// crack direction
	q_grad_vertex[crack_dir] = (1.0 - (natural_coord[0] - r1_coord[0]) / (r1_coord[1] - r1_coord[0])) * (1.0 / (crack_coord[1] - crack_coord[0])) * (1.0 - (natural_coord[2] - r2_coord[0]) / (r2_coord[1] - r2_coord[0]));

	// r2 direction
	q_grad_vertex[r2_dir] = (1.0 - (natural_coord[0] - r1_coord[0]) / (r1_coord[1] - r1_coord[0])) * (natural_coord[1] - crack_coord[0]) / (crack_coord[1] - crack_coord[0]) * (-1.0 / (r2_coord[1] - r2_coord[0]));

	for (int i = 0; i < info->DIMENSION; i++)
		q_grad_vertex[i] *= coef_vec[i];
}


double calc_virtual_crack_extension_area(J_info &J, int e, const int face_n, int sub_num, information *info)
{
	const int gp_1d = info->c.NUM_GAUSS_POINTS;
	double delta = 1.0 / (static_cast<double>(J.sub_n) * static_cast<double>(face_n));

	double virtual_crack_extension_area = 0.0;

	// calc length of element
	// double length = 0.0;
	for (int i = 0; i < face_n; i++)
	{
		for (int j = 0; j < gp_1d; j++)
		{
			double para_on_curve[MAX_DIMENSION];
			for (int k = 0; k < info->DIMENSION; k++)
			{
				if (k != J.crack_dir)
					para_on_curve[k] = -1.0;
				else
				{
					double normalized_local_para = (info->gauss_point_1D[j] + 1.0) / 2.0;
					double normalized_para = (static_cast<double>(sub_num * face_n + i) + normalized_local_para) * delta;
					para_on_curve[k] = normalized_para * 2.0 - 1.0;
				}
			}

			vector<double> jac_mat(info->DIMENSION * info->DIMENSION, 0.0);
			Make_a_tilde_prime(e, para_on_curve, jac_mat.data(), info, J.crack_dir, delta);

			vector<double> x_xi(info->DIMENSION, 0.0);
			for (int k = 0; k < info->DIMENSION; k++)
			{
				// x_xi[k] = jac_mat[J.crack_dir * info->DIMENSION + k];
				x_xi[k] = jac_mat[k * info->DIMENSION + J.crack_dir];
			}

			double val = 0.0;
			for (int k = 0; k < info->DIMENSION; k++)
				val += x_xi[k] * x_xi[k];
			val = sqrt(val);
			// length += val * info->gauss_w_1D[j];

			virtual_crack_extension_area += val * info->gauss_w_1D[j] * calc_q_1D(info->gauss_point_1D[j], i);
			// cout << calc_q_1D(info->gauss_point_1D[j], i) << " " << info->gauss_point_1D[j] << endl;
		}
		// cout << endl;
	}

	// calc subdivision area VCE [ΔA = Δ * q / 2 (q = 1)]
	#if 0
	double VCE = length * 0.5;
	#else
	double VCE = virtual_crack_extension_area;
	#endif

	#if 0
	cout << "length: " << length << " VCE: " << VCE << endl;
	cout << "virtual_crack_extension_area: " << virtual_crack_extension_area << endl;
	exit(0);
	#endif

	#if 0
	static vector<int> e_list;
	static vector<int> sub_list;
	// if not in both e_list and sub_list
	static std::vector<std::pair<int, int>> e_sub_list;
	auto it = std::find(e_sub_list.begin(), e_sub_list.end(), std::make_pair(e, sub_num));
	if (it == e_sub_list.end())
	{
		e_sub_list.emplace_back(e, sub_num);
		cout << "\033[33m";
		cout << "e: " << e << " sub_num: " << sub_num << " length: " << length << endl;
		cout << "\033[0m";
	}
	#endif

	return VCE;
}


double calc_q_1D(double normalized_para_1D, int face)
{
	double current_para = (normalized_para_1D + 1.0) / 2.0; // convert to [0, 1] range

	if (face == 1)
	{
		return (1.0 - current_para);
	}
	else
	{
		return current_para;
	}

	return 1.0;
}


double calc_q(int e, vector<double> &tilde_coord, int line, int face, J_info &J_list, information *info)
{
	int r_dir = J_list.r_dir;
	int crack_dir = J_list.crack_dir;
	int patch = J_list.p;
	double *knot_ptr_r_dir = &info->Position_Knots[info->Total_Knot_to_patch_dim[patch * info->DIMENSION + r_dir] + info->Order[patch * info->DIMENSION + r_dir]];
	double *knot_ptr_crack_dir = &info->Position_Knots[info->Total_Knot_to_patch_dim[patch * info->DIMENSION + crack_dir] + info->Order[patch * info->DIMENSION + crack_dir]];

	vector<double> natural_coord(2, 0.0);

	// r_dir natural coord
	int current_knot_r_dir = info->ENC[e * info->DIMENSION + r_dir];
	natural_coord[0] = knot_ptr_r_dir[current_knot_r_dir] + 0.5 * (tilde_coord[r_dir] + 1.0) * (knot_ptr_r_dir[current_knot_r_dir + 1] - knot_ptr_r_dir[current_knot_r_dir]);
	if (fabs(natural_coord[0] - knot_ptr_r_dir[current_knot_r_dir]) < MERGE_ERROR)
		natural_coord[0] = knot_ptr_r_dir[current_knot_r_dir];
	else if (fabs(natural_coord[0] - knot_ptr_r_dir[current_knot_r_dir + 1]) < MERGE_ERROR)
		natural_coord[0] = knot_ptr_r_dir[current_knot_r_dir + 1];

	// crack_dir natural coord
	int current_knot_crack_dir = info->ENC[e * info->DIMENSION + crack_dir];
	natural_coord[1] = knot_ptr_crack_dir[current_knot_crack_dir] + 0.5 * (tilde_coord[crack_dir] + 1.0) * (knot_ptr_crack_dir[current_knot_crack_dir + 1] - knot_ptr_crack_dir[current_knot_crack_dir]);
	if (fabs(natural_coord[1] - knot_ptr_crack_dir[current_knot_crack_dir]) < MERGE_ERROR)
		natural_coord[1] = knot_ptr_crack_dir[current_knot_crack_dir];
	else if (fabs(natural_coord[1] - knot_ptr_crack_dir[current_knot_crack_dir + 1]) < MERGE_ERROR)
		natural_coord[1] = knot_ptr_crack_dir[current_knot_crack_dir + 1];

	vector<double> r_coord(2, 0.0);
	vector<double> crack_coord(2, 0.0);

	// r_coord
	int ele_n_r_dir = info->No_Control_point[patch * info->DIMENSION + r_dir] - info->Order[patch * info->DIMENSION + r_dir];
	r_coord[0] = knot_ptr_r_dir[0];
	r_coord[1] = knot_ptr_r_dir[ele_n_r_dir];

	// crack_coord
	double delta = (knot_ptr_crack_dir[current_knot_crack_dir + 1] - knot_ptr_crack_dir[current_knot_crack_dir]) / static_cast<double>(J_list.sub_n);
	vector<double> temp(2, 0.0);
	temp[0] = knot_ptr_crack_dir[current_knot_crack_dir] + delta * line;
	temp[1] = knot_ptr_crack_dir[current_knot_crack_dir] + delta * (line + 1);
	if (face == 1)
	{
		crack_coord[0] = 0.5 * (temp[0] + temp[1]);
		crack_coord[1] = temp[1];
	}
	else
	{
		crack_coord[0] = 0.5 * (temp[0] + temp[1]);
		crack_coord[1] = temp[0];
	}

	// r direction
	double q = (1.0 - (natural_coord[1] - crack_coord[0]) / (crack_coord[1] - crack_coord[0])) * (1.0 - (natural_coord[0] - r_coord[0]) / (r_coord[1] - r_coord[0]));

	return q;
}


// Stress
double calc_equivalent_stress(double *stress)
{
	double a = (stress[0] - stress[1]) * (stress[0] - stress[1]);
	double b = (stress[1] - stress[2]) * (stress[1] - stress[2]);
	double c = (stress[2] - stress[0]) * (stress[2] - stress[0]);
	double d = stress[3] * stress[3];
	double e = stress[4] * stress[4];
	double f = stress[5] * stress[5];

	return sqrt(0.5 * (a + b + c + 6.0 * (d + e + f)));
}


double Make_a_q(int ele, double *para, double *a_inv, information *info, int crack_dir, double delta, bool coef_flag)
{
	double J = 0.0;
	double a_2x2[4], a_3x3[9];

	vector<double> R(MAX_NO_CP_ON_ELEMENT);
	vector<double> dR(MAX_NO_CP_ON_ELEMENT * info->DIMENSION);

	shape_and_dshape(R.data(), dR.data(), para, ele, coef_flag, info);
	vector<double> coef(info->DIMENSION, 1.0);
	if (coef_flag)
		coef[crack_dir] = delta;

	if (info->DIMENSION == 2)
	{
		for (int i = 0; i < info->DIMENSION; i++)
		{
			for (int j = 0; j < info->DIMENSION; j++)
			{
				a_2x2[i * 2 + j] = 0.0;
				for (int k = 0; k < info->No_Control_point_ON_ELEMENT[info->Element_patch[ele]]; k++)
				{
					int id0 = info->Controlpoint_of_Element[ele * MAX_NO_CP_ON_ELEMENT + k] * (info->DIMENSION + 1) + i;
					
					a_2x2[i * 2 + j] += dR[k * info->DIMENSION + j] * coef[j] * info->Node_Coordinate[id0];
					
					#if 0
					int id1 = info->Controlpoint_of_Element[ele * MAX_NO_CP_ON_ELEMENT + k] * info->DIMENSION + i;
					if (Total_mesh < 2)
						a_2x2[i * 2 + j] += dR[k * info->DIMENSION + j] * coef[j] * (info->Node_Coordinate[id0] + info->disp[id1] + info->disp_increment[id1]);
					else if (Total_mesh >= 2)
						a_2x2[i * 2 + j] += dR[k * info->DIMENSION + j] * coef[j] * (info->Node_Coordinate[id0] + info->disp_overlay[id1] + info->disp_overlay_increment[id1]);
					#endif
					// a_2x2[i * 2 + j] += dShape_func(k, j, para, ele, info) * (info->Node_Coordinate[id0] + info->disp[id1] + info->disp_increment[id1]);
				}	
			}
		}

		J = InverseMatrix_2x2(a_2x2);

		for (int i = 0; i < info->DIMENSION; i++)
			for (int j = 0; j < info->DIMENSION; j++)
				a_inv[i * info->DIMENSION + j] = a_2x2[i * info->DIMENSION + j];

		return J;
	}
	else if (info->DIMENSION == 3)
	{
		for (int i = 0; i < info->DIMENSION; i++)
		{
			for (int j = 0; j < info->DIMENSION; j++)
			{
				a_3x3[i * 3 + j] = 0.0;
				for (int k = 0; k < info->No_Control_point_ON_ELEMENT[info->Element_patch[ele]]; k++)
				{
					int id0 = info->Controlpoint_of_Element[ele * MAX_NO_CP_ON_ELEMENT + k] * (info->DIMENSION + 1) + i;
					
					a_3x3[i * 3 + j] += dR[k * info->DIMENSION + j] * coef[j] * info->Node_Coordinate[id0];
					
					#if 0
					int id1 = info->Controlpoint_of_Element[ele * MAX_NO_CP_ON_ELEMENT + k] * info->DIMENSION + i;
					if (Total_mesh < 2)
						a_3x3[i * 3 + j] += dR[k * info->DIMENSION + j] * coef[j] * (info->Node_Coordinate[id0] + info->disp[id1] + info->disp_increment[id1]);
					else if (Total_mesh >= 2)
						a_3x3[i * 3 + j] += dR[k * info->DIMENSION + j] * coef[j] * (info->Node_Coordinate[id0] + info->disp_overlay[id1] + info->disp_overlay_increment[id1]);
					#endif
					// a_3x3[i * 3 + j] += dShape_func(k, j, para, ele, info) * (info->Node_Coordinate[id0] + info->disp[id1] + info->disp_increment[id1]);
				}
			}
		}

		J = InverseMatrix_3x3(a_3x3);

		for (int i = 0; i < info->DIMENSION; i++)
			for (int j = 0; j < info->DIMENSION; j++)
				a_inv[i * info->DIMENSION + j] = a_3x3[i * info->DIMENSION + j];

		return J;
	}

	return J;
}


double Make_a_q_for_SSIGA(int ele_disp, double *para_disp, double *a_inv, information *info, int crack_dir, double delta, bool coef_flag)
{
	double J = 0.0;
	double a_2x2[4], a_3x3[9];
	double b_2x2[4], b_3x3[9];
	double c_2x2[4], c_3x3[9];

	// パラメータ座標再定義　(para_dispはローカル変位要素のパラメータ座標)
	vector<double> para_geo(info->DIMENSION); // ローカル形状要素パラメータ座標
	vector<double> para_glo(info->DIMENSION); // グローバル要素パラメータ座標

	// 要素番号の取得と座標系の変換
	int ele_geo = trans_local_para_to_local_geo_para(ele_disp, para_disp, para_geo.data(), info);
	int ele_glo = trans_local_para_to_global_para(ele_disp, para_disp, para_glo.data(), info);

	vector<double> R_geo(MAX_NO_CP_ON_ELEMENT);
	vector<double> R_glo(MAX_NO_CP_ON_ELEMENT);
	vector<double> dR_geo(MAX_NO_CP_ON_ELEMENT * info->DIMENSION);
	vector<double> dR_glo(MAX_NO_CP_ON_ELEMENT * info->DIMENSION);

	geo_shape_and_dshape(R_geo.data(), dR_geo.data(), para_geo.data(), ele_geo, false, info);
	shape_and_dshape(R_glo.data(), dR_glo.data(), para_glo.data(), ele_glo, false, info);

	// 変位要素空間の微分によって生じる定数
	if (coef_flag)
	{
		for (int i = 0; i < info->DIMENSION; i++)
		{
			double coef = dShapeFunc_from_paren(i, ele_disp, info);
			for (int j = 0; j < info->Geo_No_Control_point_ON_ELEMENT[info->Geo_Element_patch[ele_geo]]; j++)
				dR_geo[j * info->DIMENSION + i] *= coef;
		}
	}

	// サブ要素空間の微分によって生じる定数
	vector<double> coef(info->DIMENSION, 1.0);
	if (coef_flag)
		coef[crack_dir] = delta;
	for (int i = 0; i < info->DIMENSION; i++)
	{
		for (int j = 0; j < info->Geo_No_Control_point_ON_ELEMENT[info->Geo_Element_patch[ele_geo]]; j++)
			dR_geo[j * info->DIMENSION + i] *= coef[i];
	}

	if (info->DIMENSION == 2)
	{
		for (int i = 0; i < info->DIMENSION; i++)
		{
			for (int j = 0; j < info->DIMENSION; j++)
			{
				a_2x2[i * 2 + j] = 0.0;
				for (int k = 0; k < info->Geo_No_Control_point_ON_ELEMENT[info->Geo_Element_patch[ele_geo]]; k++)
				{
					int id0 = info->Geo_Controlpoint_of_Element[ele_geo * MAX_NO_CP_ON_ELEMENT + k] * (info->DIMENSION + 1) + i;
					a_2x2[i * 2 + j] += dR_geo[k * info->DIMENSION + j] * info->Geo_Node_Coordinate[id0];
				}
			}
		}
		for (int i = 0; i < info->DIMENSION; i++)
		{
			for (int j = 0; j < info->DIMENSION; j++)
			{
				b_2x2[i * 2 + j] = 0.0;
				for (int k = 0; k < info->No_Control_point_ON_ELEMENT[info->Element_patch[ele_glo]]; k++)
				{
					int id0 = info->Controlpoint_of_Element[ele_glo * MAX_NO_CP_ON_ELEMENT + k] * (info->DIMENSION + 1) + i;
					b_2x2[i * 2 + j] += dR_glo[k * info->DIMENSION + j] * info->Node_Coordinate[id0];
				}	
			}
		}
        for (int i = 0; i < 2; i++)
        {
			for (int j = 0; j < 2; j++)
            {
				c_2x2[i * 2 + j] = 0.0;
				for (int k = 0; k < 2; k++)
                {
                    c_2x2[i * 2 + j] += b_2x2[i * 2 + k] * a_2x2[k * 2 + j];
                }
            }
        }

		J = InverseMatrix_2x2(c_2x2);

		for (int i = 0; i < info->DIMENSION; i++)
			for (int j = 0; j < info->DIMENSION; j++)
				a_inv[i * info->DIMENSION + j] = c_2x2[i * info->DIMENSION + j];

		return J;
	}
	else if (info->DIMENSION == 3)
	{
		for (int i = 0; i < info->DIMENSION; i++)
		{
			for (int j = 0; j < info->DIMENSION; j++)
			{
				a_3x3[i * 3 + j] = 0.0;
				for (int k = 0; k < info->Geo_No_Control_point_ON_ELEMENT[info->Geo_Element_patch[ele_geo]]; k++)
				{
					int id0 = info->Geo_Controlpoint_of_Element[ele_geo * MAX_NO_CP_ON_ELEMENT + k] * (info->DIMENSION + 1) + i;
					a_3x3[i * 3 + j] += dR_geo[k * info->DIMENSION + j] * info->Geo_Node_Coordinate[id0];
				}
			}
		}
		for (int i = 0; i < info->DIMENSION; i++)
		{
			for (int j = 0; j < info->DIMENSION; j++)
			{
				b_3x3[i * 3 + j] = 0.0;
				for (int k = 0; k < info->No_Control_point_ON_ELEMENT[info->Element_patch[ele_glo]]; k++)
				{
					int id0 = info->Controlpoint_of_Element[ele_glo * MAX_NO_CP_ON_ELEMENT + k] * (info->DIMENSION + 1) + i;
					b_3x3[i * 3 + j] += dR_glo[k * info->DIMENSION + j] * info->Node_Coordinate[id0];
				}
			}
		}
        for (int i = 0; i < 3; i++)
        {
			for (int j = 0; j < 3; j++)
            {
				c_3x3[i * 3 + j] = 0.0;
				for (int k = 0; k < 3; k++)
                {
                    c_3x3[i * 3 + j] += b_3x3[i * 3 + k] * a_3x3[k * 3 + j];
                }
            }
        }

		J = InverseMatrix_3x3(c_3x3);

		for (int i = 0; i < info->DIMENSION; i++)
			for (int j = 0; j < info->DIMENSION; j++)
				a_inv[i * info->DIMENSION + j] = c_3x3[i * info->DIMENSION + j];

		return J;
	}

	return J;
}


void Make_a(int ele, double *para, double *a, information *info)
{
	double a_2x2[4], a_3x3[9];

	vector<double> R(MAX_NO_CP_ON_ELEMENT);
	vector<double> dR(MAX_NO_CP_ON_ELEMENT * info->DIMENSION);

	shape_and_dshape(R.data(), dR.data(), para, ele, false, info);
	// shape_and_dshape(R.data(), dR.data(), para, ele, true, info);

	if (info->DIMENSION == 2)
	{
		for (int i = 0; i < info->DIMENSION; i++)
		{
			for (int j = 0; j < info->DIMENSION; j++)
			{
				a_2x2[i * 2 + j] = 0.0;
				for (int k = 0; k < info->No_Control_point_ON_ELEMENT[info->Element_patch[ele]]; k++)
				{
					int id0 = info->Controlpoint_of_Element[ele * MAX_NO_CP_ON_ELEMENT + k] * (info->DIMENSION + 1) + i;
					
					a_2x2[i * 2 + j] += dR[k * info->DIMENSION + j] * info->Node_Coordinate[id0];
					
					#if 0
					int id1 = info->Controlpoint_of_Element[ele * MAX_NO_CP_ON_ELEMENT + k] * info->DIMENSION + i;
					if (Total_mesh < 2)
						a_2x2[i * 2 + j] += dR[k * info->DIMENSION + j] * (info->Node_Coordinate[id0] + info->disp[id1] + info->disp_increment[id1]);
					else if (Total_mesh >= 2)
						a_2x2[i * 2 + j] += dR[k * info->DIMENSION + j] * (info->Node_Coordinate[id0] + info->disp_overlay[id1] + info->disp_overlay_increment[id1]);
					#endif

					// a_2x2[i * 2 + j] += dShape_func(k, j, para, ele, info) * (info->Node_Coordinate[id0] + info->disp[id1] + info->disp_increment[id1]);
				}
			}
		}

		for (int i = 0; i < info->DIMENSION; i++)
			for (int j = 0; j < info->DIMENSION; j++)
				a[i * info->DIMENSION + j] = a_2x2[j * info->DIMENSION + i];
	}
	else if (info->DIMENSION == 3)
	{
		for (int i = 0; i < info->DIMENSION; i++)
		{
			for (int j = 0; j < info->DIMENSION; j++)
			{
				a_3x3[i * 3 + j] = 0.0;
				for (int k = 0; k < info->No_Control_point_ON_ELEMENT[info->Element_patch[ele]]; k++)
				{
					int id0 = info->Controlpoint_of_Element[ele * MAX_NO_CP_ON_ELEMENT + k] * (info->DIMENSION + 1) + i;
					
					a_3x3[i * 3 + j] += dR[k * info->DIMENSION + j] * info->Node_Coordinate[id0];
					
					#if 0
					int id1 = info->Controlpoint_of_Element[ele * MAX_NO_CP_ON_ELEMENT + k] * info->DIMENSION + i;
					if (Total_mesh < 2)
						a_3x3[i * 3 + j] += dR[k * info->DIMENSION + j] * (info->Node_Coordinate[id0] + info->disp[id1] + info->disp_increment[id1]);
					else if (Total_mesh >= 2)
						a_3x3[i * 3 + j] += dR[k * info->DIMENSION + j] * (info->Node_Coordinate[id0] + info->disp_overlay[id1] + info->disp_overlay_increment[id1]);
					#endif

					// a_3x3[i * 3 + j] += dShape_func(k, j, para, ele, info) * (info->Node_Coordinate[id0] + info->disp[id1] + info->disp_increment[id1]);
				}
			}
		}

		for (int i = 0; i < info->DIMENSION; i++)
			for (int j = 0; j < info->DIMENSION; j++)
				a[i * info->DIMENSION + j] = a_3x3[j * info->DIMENSION + i];
	}
}


void Make_a_tilde_prime(int ele, double *para, double *a, information *info, int crack_dir, double delta)
{
	double a_2x2[4], a_3x3[9];

	vector<double> R(MAX_NO_CP_ON_ELEMENT);
	vector<double> dR(MAX_NO_CP_ON_ELEMENT * info->DIMENSION);

	// shape_and_dshape(R.data(), dR.data(), para, ele, false, info);
	shape_and_dshape(R.data(), dR.data(), para, ele, true, info);

	vector<double> coef(info->DIMENSION, 1.0);
	coef[crack_dir] = delta;

	if (info->DIMENSION == 2)
	{
		for (int i = 0; i < info->DIMENSION; i++)
		{
			for (int j = 0; j < info->DIMENSION; j++)
			{
				a_2x2[i * 2 + j] = 0.0;
				for (int k = 0; k < info->No_Control_point_ON_ELEMENT[info->Element_patch[ele]]; k++)
				{
					int id0 = info->Controlpoint_of_Element[ele * MAX_NO_CP_ON_ELEMENT + k] * (info->DIMENSION + 1) + i;
					
					a_2x2[i * 2 + j] += dR[k * info->DIMENSION + j] * coef[j] * info->Node_Coordinate[id0];
					
					#if 0
					int id1 = info->Controlpoint_of_Element[ele * MAX_NO_CP_ON_ELEMENT + k] * info->DIMENSION + i;
					if (Total_mesh < 2)
						a_2x2[i * 2 + j] += dR[k * info->DIMENSION + j] * coef[j] * (info->Node_Coordinate[id0] + info->disp[id1] + info->disp_increment[id1]);
					else if (Total_mesh >= 2)
						a_2x2[i * 2 + j] += dR[k * info->DIMENSION + j] * coef[j] * (info->Node_Coordinate[id0] + info->disp_overlay[id1] + info->disp_overlay_increment[id1]);
					#endif

					// a_2x2[i * 2 + j] += dShape_func(k, j, para, ele, info) * (info->Node_Coordinate[id0] + info->disp[id1] + info->disp_increment[id1]);
				}
			}
		}

		for (int i = 0; i < info->DIMENSION; i++)
			for (int j = 0; j < info->DIMENSION; j++)
				a[i * info->DIMENSION + j] = a_2x2[i * info->DIMENSION + j];
	}
	else if (info->DIMENSION == 3)
	{
		for (int i = 0; i < info->DIMENSION; i++)
		{
			for (int j = 0; j < info->DIMENSION; j++)
			{
				a_3x3[i * 3 + j] = 0.0;
				for (int k = 0; k < info->No_Control_point_ON_ELEMENT[info->Element_patch[ele]]; k++)
				{
					int id0 = info->Controlpoint_of_Element[ele * MAX_NO_CP_ON_ELEMENT + k] * (info->DIMENSION + 1) + i;
					
					a_3x3[i * 3 + j] += dR[k * info->DIMENSION + j] * coef[j] * info->Node_Coordinate[id0];
					
					#if 0
					int id1 = info->Controlpoint_of_Element[ele * MAX_NO_CP_ON_ELEMENT + k] * info->DIMENSION + i;
					if (Total_mesh < 2)
						a_3x3[i * 3 + j] += dR[k * info->DIMENSION + j] * coef[j] * (info->Node_Coordinate[id0] + info->disp[id1] + info->disp_increment[id1]);
					else if (Total_mesh >= 2)
						a_3x3[i * 3 + j] += dR[k * info->DIMENSION + j] * coef[j] * (info->Node_Coordinate[id0] + info->disp_overlay[id1] + info->disp_overlay_increment[id1]);
					#endif

					// a_3x3[i * 3 + j] += dShape_func(k, j, para, ele, info) * (info->Node_Coordinate[id0] + info->disp[id1] + info->disp_increment[id1]);
				}
			}
		}

		for (int i = 0; i < info->DIMENSION; i++)
			for (int j = 0; j < info->DIMENSION; j++)
				a[i * info->DIMENSION + j] = a_3x3[i * info->DIMENSION + j];
	}
}