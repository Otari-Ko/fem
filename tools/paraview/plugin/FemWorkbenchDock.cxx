#include "FemWorkbenchDock.h"

#include <QApplication>
#include <QComboBox>
#include <QDesktopServices>
#include <QDir>
#include <QDoubleSpinBox>
#include <QFile>
#include <QFileInfo>
#include <QFormLayout>
#include <QGroupBox>
#include <QHBoxLayout>
#include <QJsonDocument>
#include <QLabel>
#include <QLineEdit>
#include <QMouseEvent>
#include <QPlainTextEdit>
#include <QProcess>
#include <QPushButton>
#include <QScrollArea>
#include <QSpinBox>
#include <QTabWidget>
#include <QTextCursor>
#include <QTimer>
#include <QUrl>
#include <QVBoxLayout>

#include <pqActiveObjects.h>
#include <pqAnimationManager.h>
#include <pqAnimationScene.h>
#include <pqApplicationCore.h>
#include <pqDataRepresentation.h>
#include <pqObjectBuilder.h>
#include <pqPipelineSource.h>
#include <pqPVApplicationCore.h>
#include <pqRenderView.h>
#include <pqServer.h>
#include <vtkCellData.h>
#include <vtkCellPicker.h>
#include <vtkDataArray.h>
#include <vtkDataSet.h>
#include <vtkNew.h>
#include <vtkRenderWindow.h>
#include <vtkSMRenderViewProxy.h>
#include <vtkSMPropertyHelper.h>
#include <vtkSMPVRepresentationProxy.h>
#include <vtkSMSourceProxy.h>
#include <sys/file.h>

namespace {
const QStringList faces = {"xmin", "xmax", "ymin", "ymax", "bottom", "top"};

QJsonObject readJson(const QString& path)
{
    QFile file(path);
    return file.open(QIODevice::ReadOnly) ? QJsonDocument::fromJson(file.readAll()).object() : QJsonObject();
}

QString readText(const QString& path, qint64 limit = 32768)
{
    if (path.isEmpty()) return {};
    QFile file(path);
    if (!file.open(QIODevice::ReadOnly)) return {};
    if (file.size() > limit) file.seek(file.size() - limit);
    return QString::fromUtf8(file.readAll());
}

void updateText(QPlainTextEdit* widget, const QString& text, bool tail = false)
{
    if (widget->toPlainText() == text) return;
    widget->setPlainText(text);
    if (tail) widget->moveCursor(QTextCursor::End);
}
}

FemWorkbenchDock::FemWorkbenchDock(QWidget* parent)
    : QDockWidget(parent), m_process(new QProcess(this))
{
    setObjectName("FemWorkbenchDock");
    setWindowTitle(tr("FEM"));
    m_workspace = qEnvironmentVariable("FEM_WORKBENCH_DIR", "build/fem_workbench");
    m_workspace = QDir(FEM_PROJECT_ROOT).absoluteFilePath(m_workspace);

    auto* root = new QWidget(this);
    root->setMinimumWidth(335);
    auto* rootLayout = new QVBoxLayout(root);
    rootLayout->setContentsMargins(8, 8, 8, 8);
    auto* tabs = new QTabWidget(root);
    rootLayout->addWidget(tabs);
    m_error = new QLabel(root);
    m_error->setWordWrap(true);
    m_error->setStyleSheet("color: #b54738;");
    m_error->hide();
    rootLayout->addWidget(m_error);
    setWidget(root);

    auto* scroll = new QScrollArea(tabs);
    scroll->setWidgetResizable(true);
    scroll->setFrameShape(QFrame::NoFrame);
    auto* work = new QWidget(scroll);
    auto* workLayout = new QVBoxLayout(work);
    workLayout->setContentsMargins(4, 6, 4, 4);
    auto* mesh = new QGroupBox(tr("Сетка куба"), work);
    auto* meshForm = new QFormLayout(mesh);
    m_size = new QDoubleSpinBox(mesh);
    m_size->setRange(0.1, 10.0);
    m_size->setValue(1.0);
    m_size->setSingleStep(0.1);
    m_divisions = new QSpinBox(mesh);
    m_divisions->setRange(1, 20);
    m_divisions->setValue(10);
    meshForm->addRow(tr("Сторона, мм"), m_size);
    meshForm->addRow(tr("Делений на сторону"), m_divisions);
    m_generate = new QPushButton(tr("Построить сетку"), mesh);
    m_generate->setObjectName("femGenerate");
    meshForm->addRow(m_generate);
    m_summary = new QLabel(tr("Постройте сетку, чтобы выбрать грани."), mesh);
    m_summary->setWordWrap(true);
    meshForm->addRow(m_summary);
    workLayout->addWidget(mesh);

    auto* bc = new QGroupBox(tr("Граничные условия"), work);
    auto* bcForm = new QFormLayout(bc);
    m_face = new QComboBox(bc);
    m_face->setObjectName("femFace");
    m_face->addItems(faces);
    m_pick = new QPushButton(tr("Выбрать грань в 3D"), bc);
    m_pick->setObjectName("femPick");
    m_pick->setCheckable(true);
    m_fix = new QPushButton(tr("Закрепить"), bc);
    m_fix->setObjectName("femFix");
    m_move = new QPushButton(tr("Задать перемещение"), bc);
    m_move->setObjectName("femMove");
    m_displacement = new QDoubleSpinBox(bc);
    m_displacement->setDecimals(4);
    m_displacement->setSingleStep(0.005);
    m_displacement->setRange(-1, 1);
    m_displacement->setValue(0.02);
    bcForm->addRow(tr("Грань"), m_face);
    bcForm->addRow(m_pick);
    bcForm->addRow(tr("Перемещение по X, мм"), m_displacement);
    auto* conditions = new QHBoxLayout;
    conditions->addWidget(m_fix);
    conditions->addWidget(m_move);
    bcForm->addRow(conditions);
    m_boundary = new QLabel(bc);
    m_boundary->setWordWrap(true);
    bcForm->addRow(m_boundary);
    workLayout->addWidget(bc);

    auto* run = new QGroupBox(tr("Расчёт"), work);
    auto* runLayout = new QVBoxLayout(run);
    auto* preparation = new QHBoxLayout;
    m_prepare = new QPushButton(tr("Подготовить JSON"), run);
    m_run = new QPushButton(tr("Запустить FEM"), run);
    m_run->setObjectName("femRun");
    preparation->addWidget(m_prepare);
    preparation->addWidget(m_run);
    runLayout->addLayout(preparation);
    m_status = new QLabel(run);
    m_status->setWordWrap(true);
    runLayout->addWidget(m_status);
    auto* viewButtons = new QHBoxLayout;
    m_showMesh = new QPushButton(tr("Сетка"), run);
    m_showResult = new QPushButton(tr("Результат"), run);
    m_showResult->setObjectName("femResult");
    m_openCsv = new QPushButton(tr("Открыть CSV"), run);
    viewButtons->addWidget(m_showMesh);
    viewButtons->addWidget(m_showResult);
    viewButtons->addWidget(m_openCsv);
    runLayout->addLayout(viewButtons);
    workLayout->addWidget(run);

    auto* details = new QTabWidget(work);
    m_log = new QPlainTextEdit(details);
    m_json = new QPlainTextEdit(details);
    m_log->setReadOnly(true);
    m_json->setReadOnly(true);
    m_log->setAccessibleName(tr("Журнал решателя"));
    m_json->setAccessibleName(tr("JSON запущенного расчёта"));
    details->addTab(m_log, tr("Журнал"));
    details->addTab(m_json, tr("JSON"));
    details->setMinimumHeight(115);
    workLayout->addWidget(details, 1);
    scroll->setWidget(work);
    tabs->addTab(scroll, tr("Постановка"));

    auto* chat = new QWidget(tabs);
    auto* chatLayout = new QVBoxLayout(chat);
    m_chat = new QPlainTextEdit(chat);
    m_chat->setReadOnly(true);
    m_chat->setAccessibleName(tr("Диалог с GLM"));
    m_key = new QLineEdit(chat);
    m_key->setEchoMode(QLineEdit::Password);
    m_key->setPlaceholderText(tr("Ключ Z.AI (или ZAI_API_KEY)"));
    m_key->setAccessibleName(tr("Ключ Z.AI"));
    m_prompt = new QLineEdit(chat);
    m_prompt->setObjectName("femPrompt");
    m_prompt->setPlaceholderText(tr("Что сделать с текущим случаем?"));
    m_prompt->setAccessibleName(tr("Сообщение GLM"));
    m_send = new QPushButton(tr("Отправить"), chat);
    chatLayout->addWidget(m_chat, 1);
    chatLayout->addWidget(m_key);
    chatLayout->addWidget(m_prompt);
    chatLayout->addWidget(m_send);
    tabs->addTab(chat, tr("GLM"));

    connect(m_generate, &QPushButton::clicked, this, [this] {
        call("mesh_build", {{"divisions", m_divisions->value()}, {"size_mm", m_size->value()}});
    });
    connect(m_fix, &QPushButton::clicked, this, [this] { setBoundary("fixed"); });
    connect(m_move, &QPushButton::clicked, this, [this] { setBoundary("move_x"); });
    connect(m_pick, &QPushButton::toggled, this, [this](bool pick) {
        if (pick) {
            const auto path = m_state.value("mesh").toObject().value("preview_path").toString();
            if (!showData(path)) m_pick->setChecked(false);
        }
    });
    connect(m_run, &QPushButton::clicked, this, [this] { call("case_run"); });
    connect(m_prepare, &QPushButton::clicked, this, [this, details] {
        details->setCurrentWidget(m_json);
        call("case_prepare");
    });
    connect(m_showMesh, &QPushButton::clicked, this, [this] {
        showData(m_state.value("mesh").toObject().value("preview_path").toString());
    });
    connect(m_showResult, &QPushButton::clicked, this, [this] {
        const auto config = m_state.value("view").toObject();
        showData(m_terminal.value("pvd_path").toString(), config.value("field").toString("CauchyMises"));
    });
    connect(m_openCsv, &QPushButton::clicked, this, [this] {
        QDesktopServices::openUrl(QUrl::fromLocalFile(m_terminal.value("csv_path").toString()));
    });
    connect(m_send, &QPushButton::clicked, this, &FemWorkbenchDock::sendChat);
    connect(m_prompt, &QLineEdit::returnPressed, this, &FemWorkbenchDock::sendChat);
    connect(m_process, &QProcess::readyReadStandardOutput, this, [this] { readOutput(); });
    connect(m_process, qOverload<int, QProcess::ExitStatus>(&QProcess::finished), this,
            [this](int code, QProcess::ExitStatus exit) {
        readOutput(true);
        if ((code != 0 || exit != QProcess::NormalExit) && m_error->isHidden()) {
            const QString detail = QString::fromUtf8(m_process->readAllStandardError()).trimmed();
            m_error->setText(detail.isEmpty() ? tr("Сервис FEM завершился с ошибкой.") : detail.section('\n', -1).left(240));
            m_error->show();
        }
        refresh();
    });
    connect(m_process, &QProcess::errorOccurred, this, [this](QProcess::ProcessError error) {
        if (error == QProcess::FailedToStart) {
            m_error->setText(m_process->errorString());
            m_error->show();
            refresh();
        }
    });
    auto* timer = new QTimer(this);
    connect(timer, &QTimer::timeout, this, &FemWorkbenchDock::refresh);
    timer->start(300);
    qApp->installEventFilter(this);
    QTimer::singleShot(0, this, &FemWorkbenchDock::refresh);
}

void FemWorkbenchDock::start(QStringList arguments, QByteArray input, bool chat)
{
    if (m_process->state() != QProcess::NotRunning) return;
    m_error->hide();
    m_output.clear();
    m_isChat = chat;
    auto environment = QProcessEnvironment::systemEnvironment();
    environment.insert("FEM_WORKBENCH_DIR", m_workspace);
    if (chat && !m_key->text().isEmpty()) environment.insert("ZAI_API_KEY", m_key->text());
    m_process->setProcessEnvironment(environment);
    m_process->setWorkingDirectory(FEM_PROJECT_ROOT);
    arguments.prepend(QStringLiteral(FEM_PROJECT_ROOT "/tools/fem_workbench.py"));
    arguments.prepend("--script");
    arguments.prepend("run");
    m_process->start(FEM_UV_EXECUTABLE, arguments);
    if (!input.isEmpty()) m_process->write(input);
    m_process->closeWriteChannel();
    refresh();
}

void FemWorkbenchDock::call(const QString& operation, const QJsonObject& arguments)
{
    start({"--call", operation, QString::fromUtf8(QJsonDocument(arguments).toJson(QJsonDocument::Compact))});
}

void FemWorkbenchDock::readOutput(bool flush)
{
    m_output += m_process->readAllStandardOutput();
    if (flush && !m_output.isEmpty() && !m_output.endsWith('\n')) m_output += '\n';
    int end = -1;
    while ((end = m_output.indexOf('\n')) >= 0) {
        const auto event = QJsonDocument::fromJson(m_output.left(end)).object();
        m_output.remove(0, end + 1);
        const QString kind = event.value("event").toString();
        const QString message = event.value("message").toString();
        if (kind == "error") {
            m_error->setText(message);
            m_error->show();
            if (m_isChat) m_chat->appendPlainText(message);
        } else if (kind == "notice") {
            m_chat->appendPlainText(message);
        } else if (kind == "tool") {
            const auto value = event.value("result").toObject();
            const QString detail = value.value("error").toString(value.value("state").toString());
            m_chat->appendPlainText(detail.isEmpty() ? message : QStringLiteral("%1 — %2").arg(message, detail));
        } else if (kind == "answer") {
            m_chat->appendPlainText(QStringLiteral("GLM\n%1\n").arg(message));
            m_history.append(QJsonObject{{"role", "user"}, {"content", m_pendingPrompt}});
            m_history.append(QJsonObject{{"role", "assistant"}, {"content", message}});
            while (m_history.size() > 12) m_history.removeFirst();
        }
    }
}

void FemWorkbenchDock::refresh()
{
    m_state = readJson(m_workspace + "/state.json");
    const auto mesh = m_state.value("mesh").toObject();
    const auto conditions = m_state.value("boundary").toObject();
    const auto run = m_state.value("run").toObject();
    const auto view = m_state.value("view").toObject();
    const QString fixed = conditions.value("fixed").toObject().value("face").toString();
    const auto movement = conditions.value("move_x").toObject();
    const QString moved = movement.value("face").toString();
    const QString preview = mesh.value("preview_path").toString();
    const QString log = run.value("log_path").toString();
    m_terminal = log.isEmpty() ? QJsonObject() : readJson(QFileInfo(log).absolutePath() + "/status.json");
    if (!log.isEmpty() && m_terminal.isEmpty()) {
        const auto directory = QFileInfo(log).absolutePath();
        QFile lock(directory + "/.running");
        if (lock.open(QIODevice::ReadOnly) && flock(lock.handle(), LOCK_SH | LOCK_NB) == 0) {
            m_terminal = readJson(directory + "/status.json");
            if (m_terminal.isEmpty()) {
                m_terminal = {{"state", "failed"}, {"error", tr("Рабочий процесс завершился без результата. См. журнал.")}};
            }
        }
    }
    const bool running = !run.isEmpty() && m_terminal.isEmpty();
    const bool succeeded = m_terminal.value("state").toString() == "succeeded";
    const bool busy = m_process->state() != QProcess::NotRunning;
    const bool editable = !busy && !running && !mesh.isEmpty();
    if (!mesh.isEmpty()) {
        m_summary->setText(tr("%1 Hex8 · %2 узлов").arg(mesh.value("elements").toInt()).arg(mesh.value("nodes").toInt()));
    }
    m_boundary->setText(tr("Закрепление — %1\nПеремещение X — %2")
                            .arg(fixed.isEmpty() ? tr("выберите грань") : fixed,
                                 moved.isEmpty() ? tr("выберите грань") :
                                   tr("%1, %2 мм").arg(moved).arg(movement.value("value_mm").toDouble())));
    const auto stateError = m_terminal.value("error").toString();
    m_status->setText(busy && run.isEmpty() ? tr("Выполняется запрос…") :
                      running ? tr("Идёт расчёт") : succeeded ? tr("Расчёт завершён. PVD и CSV готовы.") :
                      !stateError.isEmpty() ? tr("Ошибка расчёта. %1").arg(stateError) : tr("Расчёт ещё не запущен"));
    m_generate->setEnabled(!busy && !running);
    m_fix->setEnabled(editable);
    m_move->setEnabled(editable);
    m_run->setEnabled(editable && !fixed.isEmpty() && !moved.isEmpty());
    m_prepare->setEnabled(m_run->isEnabled());
    m_pick->setEnabled(!preview.isEmpty());
    m_showMesh->setEnabled(!preview.isEmpty());
    m_showResult->setEnabled(succeeded);
    m_openCsv->setEnabled(succeeded && !m_terminal.value("csv_path").toString().isEmpty());
    m_send->setEnabled(!busy);
    updateText(m_log, readText(log), true);
    updateText(m_json, readText(m_state.value("case_path").toString()));

    if (!preview.isEmpty() && preview != m_seenMesh && showData(preview)) m_seenMesh = preview;
    if (!view.isEmpty() && view != m_seenView) {
        if (showData(view.value("path").toString(), view.value("field").toString())) {
            m_seenView = view;
            m_autoResult = view.value("run_id").toString();
        }
    } else if (succeeded && run.value("run_id").toString() != m_autoResult) {
        if (showData(m_terminal.value("pvd_path").toString(), "CauchyMises")) {
            m_autoResult = run.value("run_id").toString();
        }
    }
}

void FemWorkbenchDock::setBoundary(const QString& kind)
{
    call("case_boundary", {{"face", m_face->currentText()}, {"kind", kind}, {"value_mm", m_displacement->value()}});
}

void FemWorkbenchDock::sendChat()
{
    const QString prompt = m_prompt->text().trimmed();
    if (prompt.isEmpty() || m_process->state() != QProcess::NotRunning) return;
    m_pendingPrompt = prompt;
    m_prompt->clear();
    m_chat->appendPlainText(QStringLiteral("Вы\n%1\n").arg(prompt));
    const QJsonObject request{{"prompt", prompt}, {"history", m_history}};
    start({"--chat"}, QJsonDocument(request).toJson(QJsonDocument::Compact), true);
}

bool FemWorkbenchDock::showData(const QString& path, const QString& field)
{
    if (path.isEmpty() || !QFileInfo::exists(path)) return false;
    if (m_view && m_source && m_representation && path == m_displayPath && field == m_displayField) return true;
    auto& active = pqActiveObjects::instance();
    auto* server = active.activeServer();
    auto* builder = pqApplicationCore::instance()->getObjectBuilder();
    if (!server || server->isRemote()) return false;
    if (!m_view) {
        m_readers.clear();
        m_source.clear();
        m_representation.clear();
        m_view = qobject_cast<pqRenderView*>(active.activeView());
        if (!m_view) {
            m_view = qobject_cast<pqRenderView*>(builder->createView("RenderView", server));
            if (m_view) builder->addToLayout(m_view);
        }
    }
    if (!m_view) return false;

    const bool newSource = !m_source || !m_representation || path != m_displayPath;
    if (newSource) {
        const bool mesh = field.isEmpty();
        auto entry = m_readers.value(path);
        if (!entry.first || !entry.second) {
            auto* source = builder->createReader("sources", mesh ? "XMLPolyDataReader" : "PVDReader", {path}, server);
            if (!source) return false;
            vtkSMSourceProxy::SafeDownCast(source->getProxy())->UpdatePipeline();
            auto* representation = builder->createDataRepresentation(source->getOutputPort(0), m_view);
            if (!representation) {
                builder->destroy(source);
                return false;
            }
            source->rename(mesh ? tr("FEM — сетка") : tr("FEM — расчёт"));
            source->setModifiedState(pqProxy::UNMODIFIED);
            entry = {source, representation};
            m_readers.insert(path, entry);
        }
        if (m_representation) {
            if (!m_displayField.isEmpty()) {
                vtkSMPVRepresentationProxy::SetScalarBarVisibility(m_representation->getProxy(), m_view->getProxy(), false);
            }
            m_representation->setVisible(false);
        }
        m_source = entry.first;
        m_representation = entry.second;
        m_displayPath = path;
    }
    auto* rep = vtkSMPVRepresentationProxy::SafeDownCast(m_representation->getProxy());
    if (!rep) return false;
    if (!newSource && !m_displayField.isEmpty() && field != m_displayField) {
        rep->SetScalarBarVisibility(m_view->getProxy(), false);
    }
    if (field.isEmpty()) {
        vtkSMPropertyHelper(rep, "Representation").Set("Surface With Edges");
        rep->SetScalarColoring("fem_face", vtkDataObject::FIELD_ASSOCIATION_CELLS);
    } else {
        vtkSMPropertyHelper(rep, "Representation").Set("Surface");
        if (newSource) {
            const vtkSMPropertyHelper times(m_source->getProxy(), "TimestepValues", true);
            auto* animation = pqPVApplicationCore::instance()->animationManager()->getActiveScene();
            if (times.GetNumberOfElements()) {
                const double time = times.GetAsDouble(times.GetNumberOfElements() - 1);
                if (animation) animation->setAnimationTime(time);
                vtkSMSourceProxy::SafeDownCast(m_source->getProxy())->UpdatePipeline(time);
            }
        }
        const auto association = field == "Displacement" ? vtkDataObject::FIELD_ASSOCIATION_POINTS
                                                         : vtkDataObject::FIELD_ASSOCIATION_CELLS;
        const QByteArray name = field.toUtf8();
        rep->SetScalarColoring(name.constData(), association);
        rep->SetScalarBarVisibility(m_view->getProxy(), true);
    }
    rep->RescaleTransferFunctionToDataRange();
    rep->UpdateVTKObjects();
    m_representation->setVisible(true);
    m_displayField = field;
    active.setActiveView(m_view);
    active.setActiveSource(m_source);
    if (newSource) {
        if (field.isEmpty()) m_view->resetViewDirection(1, 1, 1, 0, 0, 1);
        m_view->resetCamera();
    }
    m_view->render();
    return true;
}

bool FemWorkbenchDock::eventFilter(QObject* object, QEvent* event)
{
    if (!m_view || !m_pick->isChecked() || !m_displayField.isEmpty() || event->type() != QEvent::MouseButtonPress) {
        return QDockWidget::eventFilter(object, event);
    }
    auto* widget = qobject_cast<QWidget*>(object);
    auto* viewWidget = m_view->widget();
    auto* mouse = static_cast<QMouseEvent*>(event);
    if (widget && viewWidget && (widget == viewWidget || viewWidget->isAncestorOf(widget)) &&
        mouse->button() == Qt::LeftButton) {
        pickFace(mouse->globalPos());
        return true;
    }
    return QDockWidget::eventFilter(object, event);
}

void FemWorkbenchDock::pickFace(const QPoint& globalPosition)
{
    auto* viewWidget = m_view->widget();
    auto* proxy = m_view->getRenderViewProxy();
    const auto position = viewWidget->mapFromGlobal(globalPosition);
    const int* size = proxy->GetRenderWindow()->GetSize();
    const double x = position.x() * size[0] / double(viewWidget->width());
    const double y = size[1] - 1 - position.y() * size[1] / double(viewWidget->height());
    vtkNew<vtkCellPicker> picker;
    if (!picker->Pick(x, y, 0, proxy->GetRenderer()) || picker->GetCellId() < 0 || !picker->GetDataSet()) return;
    auto* values = picker->GetDataSet()->GetCellData()->GetArray("fem_face");
    if (!values || picker->GetCellId() >= values->GetNumberOfTuples()) return;
    const int face = static_cast<int>(values->GetTuple1(picker->GetCellId())) - 1;
    if (face < 0 || face >= faces.size()) return;
    m_face->setCurrentIndex(face);
    m_pick->setChecked(false);
}
