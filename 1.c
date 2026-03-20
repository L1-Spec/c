#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>

// 物理常数定义
#define KB          1.380649e-23    // 玻尔兹曼常数
#define AR_D        3.66e-10        // 氩气硬球直径(m)
#define AR_M        6.63e-26        // 氩气分子质量(kg)
#define T           300.0           // 系统温度(壁面&气体，K)
#define dt  1.0e-12         // 时间步长(s)   
#define STEP_MAX    200000          // 总模拟步数

// 计算域参数
#define LX          (1000*AR_D)   // 通道长度
#define LY          (500*AR_D)    // 通道宽度
#define CELL_SIZE    (2*AR_D)     // 网格大小(>粒子直径)
#define N_CELL_X     (int)(LX/CELL_SIZE)
#define N_CELL_Y     (int)(LY/CELL_SIZE)

// 粒子数量
#define N_PARTICLE   100000
double  vxz[N_CELL_X ][N_CELL_X];//网格x方向平均速度
double  vyz[N_CELL_X ][N_CELL_X];//网格y方向平均速度
// 粒子结构体
typedef struct {
    double x, y;         // 位置
    double vx, vy;       // 速度
    //double d;            // 硬球直径
    //double m;            // 质量
} Particle;

// 全局变量
Particle p[N_PARTICLE];


//主要函数声明
void init_particles();//初始化
void presssure();
void handle_collision();//碰撞后计算
void boundary();//边界计算
void output();//数据输出



//............................................主函数.......................................................................//
void main() {
    // 1. 初始化粒子
    init_particles();
    printf("初始化完成，粒子数：%d\n", N_PARTICLE);

    // 2. 主循环
    for (int step = 0; step < STEP_MAX; step++) {
      
        // 施加压力梯度体力
        presssure();
        // 边界条件
        boundary();
        // 粒子硬球碰撞
        handle_collision();

        // 每1000步输出信息
        if (step % 1000 == 0) {
            double vx_avg = 0.0;
            for (int i = 0; i < N_PARTICLE; i++)
                vx_avg += p[i].vx;
            vx_avg /= N_PARTICLE;
            printf("步数=%d, 平均x速度=%.4e m/s\n", step, vx_avg);
        }
    }
}
//............................................函数内容.....................................................................//
 //粒子初始化
void init_particles(){

    double min_dist = AR_D ;  // 最小间距（硬球直径）
    int max_attempts = 10000;    // 最大尝试次数
    
    for (int i = 0; i < N_PARTICLE; i++) {
        int attempts = 0;
        int overlap;
        
        do {
            overlap = 0;
            // 随机位置
            p[i].x =  LX*(double)rand() / RAND_MAX ;
            p[i].y = 0.5*AR_D +(double)rand() / RAND_MAX * (LY - AR_D);//Y方向需要对粒子的位置进行限制，以防粒子部分进入壁面
            
            // 检查与已初始化分子的重叠
            for (int j = 0; j < i; j++) {
                double dx = p[i].x - p[j].x;
                double dy = p[i].y - p[j].y;
                double dist = sqrt(dx*dx + dy*dy);
                
                if (dist < min_dist) {
                    overlap = 1;
                    break;
                }
            }
            attempts++;
        } while (overlap && attempts < max_attempts);
        
        if (attempts >= max_attempts) {
            fprintf(stderr, "初始化失败：无法放置分子 %d（无重叠）\n", i);
            exit(1);
        }
    }
    for (int i = 0; i < N_PARTICLE; i++) {
        p[i].vx=0;
        p[i].vy=0;
    }
}
//网格更新
void update_cell(){

}
//碰撞后速度计算
void handle_collision() {
    double sigma =  AR_D ;
    double sigma_sq = sigma * sigma;

    for (int i = 0; i <N_PARTICLE  ; i++) {
        for (int j = i + 1; j < N_PARTICLE  ; j++) {
            // 计算分子间相对位置和距离
            double dx = p[j].x -p [i].x;
            double dy = p[j].y - p[i].y;
            double r_sq = dx * dx + dy * dy;

            // 距离小于分子直径则发生碰撞
            if (r_sq < sigma_sq && r_sq > 1e-20) {  // 避免除零
                
                // 相对速度
                double dvx = p[j].vx - p[i].vx;
                double dvy = p[j].vy - p[i].vy;
                double v_rel_dot_r = dvx * dx + dvy * dy;

                // 硬球碰撞速度更新（动量、动能守恒）
                double factor =  v_rel_dot_r / r_sq;
                p[i].vx += factor * dx ;
                p[i].vy += factor * dy ;
                p[j].vx -= factor * dx ;
                p[j].vy -= factor * dy ;
                p[i].x +=p[i].vx *dt  ;
                p[i].y +=p[i].vy *dt  ;
                p[j].x +=p[j].vx *dt  ;
                p[j].y +=p[j].vy *dt  ;
    
            }
        }
    }
}
//压力驱动
void presssure(){
     
    double force_x = 1.5e-16;    
    for (int i = 0; i < N_PARTICLE; i++) {
        p[i].vx +=(force_x/AR_M)*dt;
        p[i].x  =  p[i].x  +  p[i].vx *dt;
        p[i].y  =  p[i].y  +  p[i].vy *dt;
    }

}
//边界处理
void boundary(){
    //进出口周期性
      for (int i = 0; i < N_PARTICLE; i++) {
            if (p[i].x < 0) {
                p[i].x += LX;
            } 
            else if (p[i].x > LX) {
                p[i].x -= LX;
            }
      }
    //上下壁面边界

 
}

//数据输出 
void output(){
    for (int i = 1; i <= N_CELL_X; i++) {
        for (int j = 1; j <=N_CELL_Y; j++) {
            vxz[i][j]=0;
            vyz[i][j]=0;
            for (int m = 0; m <  N_PARTICLE; i++) {
                int n=0;
                if(p[m].x>i-1&&p[m].x<=i&&p[m].y>j-1&&p[m].y<=j){
                    vxz[i][j]+=p[m].vx;
                    vyz[i][j]+=p[m].vy;
                    n++;
                }
            }
        }        
    }


}